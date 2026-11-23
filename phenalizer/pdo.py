"""Organoid (PDO) finding: split every region into separate organoids and give each cell a PDO id.

Two methods share one interface (``find_pdos``):

``watershed``
    A signal image is built from the cell coordinates (pixel = highest value across the
    chosen markers, converted to ranks within the region so z-scored and asinh data behave
    the same), smoothed
    with a Gaussian, and segmented like SPACEc's ``sp.tl.label_tissue`` (sobel elevation map,
    watershed from pixels below the lower cut-off and above the upper cut-off, holes filled,
    connected pieces labelled). Cells take the label of the pixel they fall on.
``graph``
    Image-free. Two cells are neighbours if they lie closer than ``neighbour_distance``;
    the connected components of that neighbour graph are the organoids.

In both cases organoids with fewer than ``min_cells`` cells are dropped, their cells and
all cells outside any organoid stay unassigned (missing value). Organoids are numbered per
region from top to bottom, left to right, and the id is unique across the project:
``<unique_region>_PDO001``.

Settings come from the ``pdo`` section of ``settings.yaml`` (see ``phenalizer/settings.py``)::

    pdo:
      method: watershed
      markers: [E-cadherin, Pan-Cytokeratin]
      lower_cutoff_percentile: 20
      upper_cutoff_percentile: 60
      sigma: 9
      min_cells: 20
      neighbour_distance: 30      # graph method only
      split_by_lumen: false       # watershed: split touching organoids at their lumens
      min_lumen_px: 300           # watershed: smallest hole (pixels) that counts as a lumen
      close_px: null              # watershed: close gaps up to about 2 x this many pixels in the mask
      solid_regions: []           # regions of solid tissue: marked (obs PDO_solid), never split

``split_by_lumen``
    Holes enclosed by an organoid (after the watershed, before holes are filled) are taken as
    lumens. An object with two or more lumens is split: every pixel joins its nearest lumen.
    Meant for loosely packed regions; in compact or solid tissue, gaps look like lumens.
``close_px``
    Morphological closing (disk of this radius) of the organoid mask before holes are filled.
    In sparse rings the cells lie further apart than the smoothing bridges, so a ring falls
    apart into pieces of a few cells that ``min_cells`` then drops; closing joins them. It can
    also join neighbouring organoids, which ``split_by_lumen`` separates again.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
from scipy import ndimage as ndi
from scipy.sparse.csgraph import connected_components
from scipy.stats import rankdata
from skimage.exposure import rescale_intensity
from skimage.filters import gaussian, sobel
from skimage.morphology import binary_closing, disk
from skimage.segmentation import watershed

METHODS = ("watershed", "graph")
UNASSIGNED_COLOR = "#bdbdbd"
# Organoid colours: matplotlib tab20 without its two greys, so no organoid looks unassigned.
# (The repo has no BIH palette yet; replace this list once it does.)
PDO_COLORS = [c for i, c in enumerate(plt.get_cmap("tab20").colors) if i not in (14, 15)]


# ---------------------------------------------------------------------------------------
# per-region label functions: coordinates in -> integer label per cell (0 = unassigned)
# ---------------------------------------------------------------------------------------
def _cell_signal(adata, markers):
    """Highest value across ``markers`` per cell (all ones without markers = plain cell density)."""
    if not markers:
        return np.ones(adata.n_obs)
    missing = [m for m in markers if m not in adata.var_names]
    if missing:
        raise ValueError(f"pdo.markers not found in adata.var_names: {missing}")
    X = adata[:, list(markers)].X
    if hasattr(X, "toarray"):
        X = X.toarray()
    signal = np.nanmax(np.asarray(X, dtype=float), axis=1)
    return np.nan_to_num(signal, nan=np.nanmin(signal) if np.isfinite(signal).any() else 0.0)


def _split_by_lumen(foreground, filled, labelled, min_lumen_px=300):
    """Split every object of ``labelled`` with two or more lumens; every pixel joins its nearest lumen.

    Lumens are the holes that ``binary_fill_holes`` closed (``filled & ~foreground``) with at
    least ``min_lumen_px`` pixels. Objects with 0 or 1 lumen keep their label (renumbered).
    """
    holes, n_holes = ndi.label(filled & ~foreground)
    if n_holes:
        sizes = np.bincount(holes.ravel())
        small = np.flatnonzero(sizes < int(min_lumen_px))
        holes[np.isin(holes, small[small > 0])] = 0
    out = np.zeros_like(labelled)
    next_id = 1
    for obj, box in enumerate(ndi.find_objects(labelled), start=1):
        if box is None:
            continue
        piece = labelled[box] == obj
        lumen_ids = np.unique(holes[box][piece])
        lumen_ids = lumen_ids[lumen_ids > 0]
        if lumen_ids.size <= 1:
            out[box][piece] = next_id
            next_id += 1
            continue
        seeds = np.zeros(piece.shape, dtype=int)
        lumen_mask = np.zeros(piece.shape, dtype=bool)
        for k, h in enumerate(lumen_ids):
            here = (holes[box] == h) & piece
            seeds[here] = next_id + k
            lumen_mask |= here
        distance = ndi.distance_transform_edt(~lumen_mask)
        split = watershed(distance, seeds, mask=piece)
        out[box][piece] = split[piece]
        next_id += lumen_ids.size
    return out


def watershed_labels(x, y, signal, lower_cutoff_percentile=20, upper_cutoff_percentile=60, sigma=9,
                     split_by_lumen=False, min_lumen_px=300, close_px=None):
    """Label cells of one region by a watershed on a smoothed signal image. 0 = no organoid.

    Reproduces ``sp.tl.label_tissue`` without its plotting and printing. The two cut-offs
    are percentiles (0-100) of the non-empty pixels of the smoothed image.
    """
    if not (0 <= lower_cutoff_percentile < upper_cutoff_percentile <= 100):
        raise ValueError("pdo: need 0 <= lower_cutoff_percentile < upper_cutoff_percentile <= 100.")
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0)
    labels = np.zeros(len(x), dtype=int)
    if ok.sum() < 2:
        return labels
    xi = np.floor(x[ok]).astype(int)
    yi = np.floor(y[ok]).astype(int)
    image = np.zeros((yi.max() + 1, xi.max() + 1), dtype=float)
    # Ranks within the region (0-1]: adata.X may be z-scored (negative) or asinh-transformed,
    # and the cut-offs are percentiles, so only the order matters. Per region, so a region's
    # result does not depend on which other regions are in the AnnData.
    weight = rankdata(np.asarray(signal, dtype=float)[ok]) / ok.sum()
    np.maximum.at(image, (yi, xi), weight)

    smooth = rescale_intensity(gaussian(image, sigma=sigma, preserve_range=True), out_range=(0, 1))
    nonzero = smooth[smooth > 0]
    if nonzero.size == 0:
        return labels
    lower = float(np.percentile(nonzero, lower_cutoff_percentile))
    upper = float(np.percentile(nonzero, upper_cutoff_percentile))
    if lower >= upper:
        return labels

    elevation = sobel(smooth)
    markers = np.zeros(smooth.shape, dtype=int)
    markers[smooth <= lower] = 1
    markers[smooth >= upper] = 2
    segmentation = watershed(elevation, markers)
    foreground = segmentation == 2          # watershed labels every pixel 1 (background) or 2
    if close_px:
        foreground = binary_closing(foreground, disk(int(close_px)))
    segmentation = ndi.binary_fill_holes(foreground)
    labelled, _ = ndi.label(segmentation)
    if split_by_lumen:
        labelled = _split_by_lumen(foreground, segmentation, labelled, min_lumen_px=min_lumen_px)
    labels[ok] = labelled[yi, xi]
    return labels


def graph_labels(x, y, neighbour_distance=30):
    """Label cells of one region as connected components of a distance-threshold graph."""
    from sklearn.neighbors import radius_neighbors_graph

    coords = np.column_stack([np.asarray(x, dtype=float), np.asarray(y, dtype=float)])
    ok = np.isfinite(coords).all(axis=1)
    labels = np.zeros(len(coords), dtype=int)
    if ok.sum() == 0:
        return labels
    graph = radius_neighbors_graph(coords[ok], radius=float(neighbour_distance), include_self=False)
    _, component = connected_components(graph, directed=False)
    labels[ok] = component + 1
    return labels


def _renumber(labels, x, y, min_cells):
    """Drop organoids below ``min_cells`` and number the rest top to bottom, left to right."""
    out = np.zeros(len(labels), dtype=int)
    ids, counts = np.unique(labels[labels > 0], return_counts=True)
    keep = ids[counts >= int(min_cells)]
    if keep.size == 0:
        return out
    cy = ndi.mean(np.asarray(y, dtype=float), labels, keep)
    cx = ndi.mean(np.asarray(x, dtype=float), labels, keep)
    order = np.lexsort((cx, cy))             # primary key y (top first), then x (left first)
    new_id = {int(old): new + 1 for new, old in enumerate(keep[order])}
    for old, new in new_id.items():
        out[labels == old] = new
    return out


# ---------------------------------------------------------------------------------------
# the one interface used by notebooks
# ---------------------------------------------------------------------------------------
def find_pdos(adata, pdo_settings, method=None, region_col="unique_region", x_col="x", y_col="y",
              pdo_col="PDO_id", verbose=True):
    """Find organoids in every region and write ``adata.obs[pdo_col]`` (in place).

    Parameters
    ----------
    adata : AnnData
        Needs ``obs[region_col]``, ``obs[x_col]``, ``obs[y_col]``.
    pdo_settings : dict
        The ``pdo`` section of settings.yaml (``settings["pdo"]``).
    method : str, optional
        Overrides ``pdo_settings["method"]`` ("watershed" or "graph").

    Returns
    -------
    summary : DataFrame
        One row per region: method, n_organoids, n_cells, n_assigned, n_unassigned,
        cells_per_organoid_median/min/max.
    """
    method = method or pdo_settings.get("method", "watershed")
    if method not in METHODS:
        raise ValueError(f"pdo.method must be one of {METHODS}, got {method!r}")
    for col in (region_col, x_col, y_col):
        if col not in adata.obs.columns:
            raise KeyError(f"adata.obs is missing column {col!r}")
    min_cells = int(pdo_settings.get("min_cells", 1))
    x_all = pd.to_numeric(adata.obs[x_col], errors="coerce").to_numpy(dtype=float)
    y_all = pd.to_numeric(adata.obs[y_col], errors="coerce").to_numpy(dtype=float)
    signal_all = _cell_signal(adata, pdo_settings.get("markers") or []) if method == "watershed" else None
    regions = adata.obs[region_col].astype(str).to_numpy()
    solid = [str(r) for r in (pdo_settings.get("solid_regions") or [])]
    unknown = sorted(set(solid) - set(regions))
    if unknown and verbose:
        print(f"[pdo] solid_regions not in this AnnData (ignored): {unknown}")

    ids = np.full(adata.n_obs, None, dtype=object)
    rows = []
    for region in pd.unique(regions):
        idx = np.flatnonzero(regions == region)
        x, y = x_all[idx], y_all[idx]
        if method == "watershed":
            raw = watershed_labels(
                x, y, signal_all[idx],
                lower_cutoff_percentile=pdo_settings.get("lower_cutoff_percentile", 20),
                upper_cutoff_percentile=pdo_settings.get("upper_cutoff_percentile", 60),
                sigma=pdo_settings.get("sigma", 9),
                split_by_lumen=bool(pdo_settings.get("split_by_lumen", False)) and region not in solid,
                min_lumen_px=pdo_settings.get("min_lumen_px", 300),
                close_px=pdo_settings.get("close_px"),
            )
        else:
            raw = graph_labels(x, y, neighbour_distance=pdo_settings.get("neighbour_distance", 30))
        labels = _renumber(raw, x, y, min_cells)
        assigned = labels > 0
        ids[idx[assigned]] = [f"{region}_PDO{n:03d}" for n in labels[assigned]]
        sizes = np.bincount(labels[assigned])[1:] if assigned.any() else np.array([], dtype=int)
        rows.append({
            "region": region, "method": method, "n_organoids": int(sizes.size), "n_cells": int(len(idx)),
            "n_assigned": int(assigned.sum()), "n_unassigned": int((~assigned).sum()),
            "cells_per_organoid_median": float(np.median(sizes)) if sizes.size else np.nan,
            "cells_per_organoid_min": int(sizes.min()) if sizes.size else 0,
            "cells_per_organoid_max": int(sizes.max()) if sizes.size else 0,
        })
        if solid:
            rows[-1]["solid"] = region in solid
        if verbose:
            print(f"[pdo] {region}: {sizes.size} organoids, {(~assigned).sum()} of {len(idx)} cells unassigned")

    adata.obs[pdo_col] = pd.Categorical(ids)      # None -> NaN (unassigned)
    if solid:
        adata.obs[f"{pdo_col.removesuffix('_id')}_solid"] = np.isin(regions, solid)
    # the optional keys are recorded only when they are switched on, so old runs keep their params
    off = {"split_by_lumen": False, "min_lumen_px": 300, "close_px": None, "solid_regions": []}
    adata.uns[f"{pdo_col}_params"] = {"method": method, **{
        k: v for k, v in pdo_settings.items() if v is not None and not (k in off and v == off[k])}}
    return pd.DataFrame(rows)


def pdo_number(ids):
    """Organoid number within its region from ids like ``..._PDO007`` (NaN stays NaN)."""
    s = pd.Series(ids).astype("string")
    return pd.to_numeric(s.str.extract(r"_PDO(\d+)$")[0], errors="coerce")


# ---------------------------------------------------------------------------------------
# plots
# ---------------------------------------------------------------------------------------
def plot_pdo_region(adata, region, ax=None, region_col="unique_region", x_col="x", y_col="y",
                    pdo_col="PDO_id", size=3, title=None, number_fontsize=8):
    """QC plot of one region: cells coloured by organoid, numbered; unassigned cells grey.

    y is inverted so the plot matches the image orientation (as in the pipeline notebooks).
    """
    obs = adata.obs[adata.obs[region_col].astype(str) == str(region)]
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6), dpi=120)
    x = pd.to_numeric(obs[x_col], errors="coerce").to_numpy(dtype=float)
    y = pd.to_numeric(obs[y_col], errors="coerce").to_numpy(dtype=float)
    number = pdo_number(obs[pdo_col]).to_numpy(dtype=float)
    unassigned = ~np.isfinite(number)
    ax.scatter(x[unassigned], y[unassigned], s=size, c=UNASSIGNED_COLOR, linewidths=0, rasterized=True)
    if (~unassigned).any():
        n = number[~unassigned].astype(int)
        colors = np.asarray(PDO_COLORS)[(n - 1) % len(PDO_COLORS)]
        ax.scatter(x[~unassigned], y[~unassigned], s=size, c=colors, linewidths=0, rasterized=True)
        for k in np.unique(n):
            sel = n == k
            txt = ax.text(x[~unassigned][sel].mean(), y[~unassigned][sel].mean(), str(k),
                          ha="center", va="center", fontsize=number_fontsize, fontweight="bold", color="black")
            txt.set_path_effects([path_effects.withStroke(linewidth=2, foreground="white")])
    n_org = int(np.unique(number[~unassigned]).size)
    short = str(region).split("_")[-1]
    ax.set_title(title or f"{short}: {n_org} organoids, {int(unassigned.sum())} of {len(obs)} cells unassigned", fontsize=9)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)
    return ax


def plot_pdo_all_regions(adata, region_col="unique_region", n_columns=4, panel=4.5, **kwargs):
    """One QC panel per region (see ``plot_pdo_region``). Returns the figure."""
    regions = list(pd.unique(adata.obs[region_col].astype(str)))
    n_rows = int(np.ceil(len(regions) / n_columns))
    fig, axes = plt.subplots(n_rows, n_columns, figsize=(panel * n_columns, panel * n_rows), dpi=110)
    axes = np.atleast_1d(axes).ravel()
    for ax, region in zip(axes, regions):
        plot_pdo_region(adata, region, ax=ax, region_col=region_col, **kwargs)
    for ax in axes[len(regions):]:
        ax.axis("off")
    fig.tight_layout()
    return fig


def compare_methods(adata, pdo_settings, regions, methods=METHODS, region_col="unique_region", **kwargs):
    """Run every method on the given regions and plot them side by side (rows = regions).

    Returns (summary DataFrame, figure). ``adata`` is not changed.
    """
    import anndata as ad

    sub = adata[adata.obs[region_col].astype(str).isin([str(r) for r in regions])].copy()
    summaries = []
    fig, axes = plt.subplots(len(regions), len(methods), figsize=(5.5 * len(methods), 5.5 * len(regions)), dpi=110,
                             squeeze=False)
    for j, method in enumerate(methods):
        trial = ad.AnnData(X=sub.X, obs=sub.obs.copy(), var=sub.var.copy())
        summaries.append(find_pdos(trial, pdo_settings, method=method, region_col=region_col, verbose=False))
        for i, region in enumerate(regions):
            plot_pdo_region(trial, region, ax=axes[i, j], region_col=region_col, **kwargs)
            axes[i, j].set_title(f"{method} | " + axes[i, j].get_title(), fontsize=9)
    fig.tight_layout()
    summary = pd.concat(summaries, ignore_index=True).sort_values(["region", "method"]).reset_index(drop=True)
    return summary, fig


# ---------------------------------------------------------------------------------------
# organoid table
# ---------------------------------------------------------------------------------------
def pdo_table(adata, cluster_col=None, metadata_cols=None, pdo_col="PDO_id", region_col="unique_region",
              slide_col="qptiff_file", x_col="x", y_col="y", area_col="area", layer=None):
    """One row per organoid: where it is, how big, mean marker expression, cluster proportions.

    Columns
    -------
    PDO_id, unique_region, slide, PDO_number, <metadata columns>,
    solid (only when pdo.solid_regions is set: the organoid lies in a solid-tissue region),
    n_cells, area_cells (sum of cell areas), area_hull (convex hull of the cell centres),
    centroid_x, centroid_y (pixels, same units as obs x/y),
    mean_<marker> (mean of ``adata.X`` or ``layer`` per marker; for intensity levels build an
    asinh layer with ``phenalizer.preprocessing.asinh_layer_from_features`` and pass ``layer="asinh"``),
    prop_<cluster> (fraction of the organoid's cells in each cluster of ``cluster_col``).

    Unassigned cells (missing PDO_id) are left out. ``metadata_cols`` defaults to
    ``adata.uns["metadata_columns"]`` (written by notebook 03.1).
    """
    from scipy.spatial import ConvexHull
    from scipy.spatial import QhullError

    obs = adata.obs
    if pdo_col not in obs.columns:
        raise KeyError(f"adata.obs has no {pdo_col!r}; run find_pdos first.")
    if metadata_cols is None:
        metadata_cols = list(adata.uns.get("metadata_columns", []))
    metadata_cols = [c for c in metadata_cols if c in obs.columns and c not in (region_col, slide_col)]

    assigned = obs[pdo_col].notna().to_numpy()
    ids = obs[pdo_col].astype(str).to_numpy()[assigned]
    sub = obs.loc[assigned].copy()
    sub["_pdo"] = ids
    groups = sub.groupby("_pdo", sort=True)

    first = groups.first()
    table = pd.DataFrame(index=first.index)
    table.index.name = pdo_col
    table["unique_region"] = first[region_col].astype(str)
    table["slide"] = first[slide_col].astype(str) if slide_col in sub.columns else ""
    table["PDO_number"] = pdo_number(table.index.to_series()).astype(int).to_numpy()
    for col in metadata_cols:
        table[col] = first[col].to_numpy()
        if groups[col].nunique(dropna=False).max() > 1:
            raise ValueError(f"metadata column {col!r} is not constant within an organoid.")

    solid_col = f"{pdo_col.removesuffix('_id')}_solid"
    if solid_col in sub.columns:
        table["solid"] = groups[solid_col].first().astype(bool)
    table["n_cells"] = groups.size()
    x = pd.to_numeric(sub[x_col], errors="coerce")
    y = pd.to_numeric(sub[y_col], errors="coerce")
    table["area_cells"] = groups[area_col].sum() if area_col in sub.columns else np.nan
    hull = {}
    for pdo_id, idx in groups.indices.items():
        pts = np.column_stack([x.to_numpy()[idx], y.to_numpy()[idx]])
        try:
            hull[pdo_id] = ConvexHull(pts).volume       # in 2-D, "volume" is the area
        except (QhullError, ValueError):
            hull[pdo_id] = 0.0
    table["area_hull"] = pd.Series(hull)
    table["centroid_x"] = x.groupby(sub["_pdo"]).mean()
    table["centroid_y"] = y.groupby(sub["_pdo"]).mean()

    X = adata.layers[layer] if layer else adata.X
    X = X[assigned]
    if hasattr(X, "toarray"):
        X = X.toarray()
    expr = pd.DataFrame(np.asarray(X, dtype=float), columns=[f"mean_{m}" for m in adata.var_names])
    expr["_pdo"] = ids
    table = table.join(expr.groupby("_pdo").mean())

    if cluster_col is not None:
        if cluster_col not in obs.columns:
            raise KeyError(f"adata.obs has no cluster column {cluster_col!r}")
        prop = pd.crosstab(sub["_pdo"], sub[cluster_col].astype(str), normalize="index")
        prop.columns = [f"prop_{c}" for c in prop.columns]
        table = table.join(prop).fillna({c: 0.0 for c in prop.columns})

    table = table.reset_index()
    return table.sort_values(["slide", "unique_region", "PDO_number"]).reset_index(drop=True)
