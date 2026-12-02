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
      lumen_markers: []           # lumen_readout: markers read in each organoid's lumen
      lumen_min_cells: 1.0        # lumen_readout: smallest lumen, fraction of the region's median cell area
      lumen_close_px: 6           # lumen_readout: closing that bridges gaps between an organoid's cells
      lumen_cell_margin_px: 2     # lumen_readout: distance of lumen pixels from any cell mask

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
    off = {"split_by_lumen": False, "min_lumen_px": 300, "close_px": None, "solid_regions": [],
           "lumen_markers": [], "lumen_min_cells": 1.0, "lumen_close_px": 6, "lumen_cell_margin_px": 2}
    adata.uns[f"{pdo_col}_params"] = {"method": method, **{
        k: v for k, v in pdo_settings.items() if v is not None and not (k in off and v == off[k])}}
    return pd.DataFrame(rows)


def pdo_unassigned_table(adata, by, pdo_col="PDO_id", region_col="unique_region", exclude_regions=None):
    """Cells and unassigned fraction per group, to check whether PDO finding loses some cells more than others.

    ``by``: one obs column (e.g. the metacluster column) or a list of columns (e.g. [metacluster,
    genotype_treatment]). ``exclude_regions``: regions left out (e.g. ``pdo.solid_regions``).
    Returns one row per group: cells, unassigned, frac_unassigned, share_of_unassigned (of all
    unassigned cells counted), share_of_cells.
    """
    by = [by] if isinstance(by, str) else list(by)
    obs = adata.obs
    if pdo_col not in obs.columns:
        raise KeyError(f"adata.obs has no {pdo_col!r}; run find_pdos first.")
    keep = ~obs[region_col].astype(str).isin([str(r) for r in (exclude_regions or [])]).to_numpy()
    d = obs.loc[keep, by].astype(str).copy()
    d["_un"] = obs.loc[keep, pdo_col].isna().to_numpy()
    g = d.groupby(by, sort=True)["_un"]
    table = pd.DataFrame({"cells": g.size(), "unassigned": g.sum().astype(int)})
    table["frac_unassigned"] = table["unassigned"] / table["cells"]
    table["share_of_unassigned"] = table["unassigned"] / max(int(table["unassigned"].sum()), 1)
    table["share_of_cells"] = table["cells"] / table["cells"].sum()
    return table.reset_index()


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


# ---------------------------------------------------------------------------------------
# lumen readout: secreted markers in each organoid's lumen (needs region TIFFs + cell masks)
# ---------------------------------------------------------------------------------------
# feature-table columns that are not image channels (written by 02.1 segmentation)
MORPHOLOGY_COLUMNS = ("label", "y", "x", "area", "eccentricity", "perimeter", "convex_area",
                      "axis_major_length", "axis_minor_length")


def export_masks(pickle_dir, out_dir, overwrite=False, verbose=True):
    """Write the Mesmer cell masks of every ``seg_output_<region>__<seg_model>.pickle`` (or the old
    ``seg_output_<region>.pickle``) to ``<region>_masks.npz``.

    The pickles (``pickle_dir``, i.e. ``phenalizer.directories.pickle_dir``) hold the full image
    and are ~1.6 GB per region; the masks alone are ~1 MB. Mask label n = row with label n in
    ``<region>_features.csv``. Existing files are kept unless ``overwrite``. Returns the regions written.
    """
    import glob
    import os
    import pickle

    from phenalizer import segstate

    os.makedirs(out_dir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(str(pickle_dir), "seg_output_*.pickle")))
    if not files:
        raise FileNotFoundError(f"no seg_output_*.pickle in {pickle_dir}")
    # seg_output_<region>__<seg_model>.pickle (or the old seg_output_<region>.pickle): one per region
    by_region = {}
    for path in files:
        parsed = segstate.parse_name(os.path.basename(path))
        if parsed:
            by_region.setdefault(parsed[1], []).append(path)
    twice = {r: [os.path.basename(p) for p in ps] for r, ps in by_region.items() if len(ps) > 1}
    if twice:
        raise ValueError(f"several seg_output pickles for one region in {pickle_dir}: {twice}")
    written = []
    for region, (path,) in sorted(by_region.items()):
        out = os.path.join(str(out_dir), f"{region}_masks.npz")
        if os.path.exists(out) and not overwrite:
            continue
        with open(path, "rb") as f:
            masks = np.squeeze(np.asarray(pickle.load(f)["masks"]))
        np.savez_compressed(out, masks=masks.astype(np.uint32))
        written.append(region)
        if verbose:
            print(f"[pdo] masks {region}: {masks.shape}, {int(masks.max())} cells")
    return written


def _image_pages(feature_columns, markers):
    """TIFF page of every marker: page k = k-th image channel column of the feature table."""
    channels = [c for c in feature_columns if c not in MORPHOLOGY_COLUMNS]
    pages = {}
    for m in markers:
        hits = [k for k, c in enumerate(channels) if c == m or c.replace(" ", ".") == m]
        if len(hits) != 1:
            raise KeyError(f"lumen marker {m!r} not found (or not unique) among the feature-table channels.")
        pages[m] = hits[0]
    return pages, len(channels)


def _lumen_region(job):
    """One region: lumen mask and marker means per organoid (runs in a worker process)."""
    from skimage.morphology import binary_dilation
    import tifffile

    region, groups, paths, markers, opts = job
    masks = np.load(paths["masks"])["masks"]
    feature_columns = pd.read_csv(paths["features"], nrows=0).columns
    if opts.get("channels_dir"):
        from phenalizer import channels as chn
        chn.check_feature_table(feature_columns, chn.region_channels(opts["channels_dir"], region), where=f"{region}: ")
    pages, n_channels = _image_pages(feature_columns, markers + opts["overlay_markers"])
    with tifffile.TiffFile(paths["image"]) as tif:
        if len(tif.pages) != n_channels:
            raise ValueError(f"{region}: TIFF has {len(tif.pages)} pages, feature table {n_channels} channels.")
        img = {m: tif.pages[k].asarray() for m, k in pages.items()}
        if img[next(iter(img))].shape != masks.shape:
            raise ValueError(f"{region}: mask shape {masks.shape} differs from the TIFF.")

    cell_area = np.bincount(masks.ravel())[1:]
    min_px = float(opts["lumen_min_cells"]) * float(np.median(cell_area[cell_area > 0]))
    cells_any = masks > 0
    near_cells = binary_dilation(cells_any, disk(int(opts["lumen_cell_margin_px"]))) \
        if opts["lumen_cell_margin_px"] else cells_any
    glass = ~ndi.binary_dilation(cells_any, iterations=30)
    background = {m: float(np.median(img[m][glass])) if glass.any() else np.nan for m in markers}
    boxes = ndi.find_objects(masks)
    close_px = int(opts["lumen_close_px"])
    pad = 2 * close_px
    lumen_all = np.zeros(masks.shape, bool) if opts["overlay_dir"] else None
    rows = []
    for pdo_id, labels in groups.items():
        bb = [boxes[l - 1] for l in labels if 0 < l <= len(boxes) and boxes[l - 1] is not None]
        if not bb:
            continue
        box = (slice(max(min(b[0].start for b in bb) - pad, 0), min(max(b[0].stop for b in bb) + pad, masks.shape[0])),
               slice(max(min(b[1].start for b in bb) - pad, 0), min(max(b[1].stop for b in bb) + pad, masks.shape[1])))
        own = np.isin(masks[box], labels)
        lumen = ndi.binary_fill_holes(binary_closing(own, disk(close_px))) & ~near_cells[box]
        lab, n = ndi.label(lumen)
        n_pieces = 0
        if n:
            sizes = np.bincount(lab.ravel())
            keep = np.flatnonzero(sizes >= min_px)
            keep = keep[keep > 0]
            lumen = np.isin(lab, keep)
            n_pieces = int(keep.size)
        if lumen_all is not None:
            lumen_all[box] |= lumen
        row = {opts["pdo_col"]: pdo_id}
        row.update({"lumen_px": int(lumen.sum()), "lumen_pieces": n_pieces, "lumen_min_px": round(min_px, 1)})
        for m in markers:
            ch = img[m][box]
            lm = float(ch[lumen].mean()) if lumen.any() else np.nan
            cm = float(ch[own].mean())
            bg = background[m]
            row.update({f"lumen_mean_{m}": lm, f"cells_mean_{m}": cm, f"background_{m}": bg,
                        f"lumen_over_cells_{m}": lm / cm if cm > 0 else np.nan,
                        f"lumen_over_cells_minus_bg_{m}": (lm - bg) / (cm - bg) if cm > bg else np.nan})
        rows.append(row)

    if opts["overlay_dir"]:
        _plot_lumen_overlay(region, masks, groups, lumen_all, img, opts["overlay_markers"] or markers[:1],
                            opts["overlay_dir"])
    return rows


def _plot_lumen_overlay(region, masks, groups, lumen_all, img, show, overlay_dir, step=2):
    """Marker images (2x downsampled) with organoid cells (white), unassigned cells (orange), lumen (cyan)."""
    import os
    from skimage.segmentation import find_boundaries

    org = np.isin(masks, [l for ls in groups.values() for l in ls])
    unassigned = (masks > 0) & ~org
    fig, axes = plt.subplots(1, len(show), figsize=(8 * len(show), 8 * masks.shape[0] / masks.shape[1] + 0.6),
                             dpi=110, squeeze=False)
    for ax, m in zip(axes[0], show):
        ch = img[m][::step, ::step].astype(float)
        v = np.percentile(ch[ch > 0], 99.5) if (ch > 0).any() else 1.0
        ax.imshow(np.clip(ch / v, 0, 1), cmap="gray")
        ax.contour(find_boundaries(org[::step, ::step]), levels=[0.5], colors="white", linewidths=0.2)
        ax.contour(unassigned[::step, ::step], levels=[0.5], colors="orange", linewidths=0.3)
        ax.contour(lumen_all[::step, ::step], levels=[0.5], colors="cyan", linewidths=0.6)
        ax.set_title(f"{region.split('_')[-3]} {region.split('_')[-1]} {m}: organoid cells white, "
                     "unassigned orange, lumen cyan", fontsize=8)
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(str(overlay_dir), f"{region}_lumen.png"), bbox_inches="tight")
    plt.close(fig)


def lumen_readout(adata, pdo_settings, segmentation_dir, masks_dir, image_dir, pdo_col="PDO_id",
                  region_col="unique_region", x_col="x", y_col="y", overlay_dir=None, overlay_markers=None,
                  n_jobs=1, verbose=True, channels_dir=None):
    """Mean intensity of ``pdo_settings["lumen_markers"]`` in the lumen of every organoid.

    Secreted markers sit in the lumen, where there are no cells, so per-cell values miss them.
    Per organoid: its Mesmer cell masks -> closing (``lumen_close_px``) -> fill holes -> minus all
    cell masks dilated by ``lumen_cell_margin_px`` -> pieces of at least ``lumen_min_cells`` x the
    median cell area of the region = lumen. Intensities are raw TIFF values (not asinh).

    Inputs: ``<segmentation_dir>/<region>_features.csv`` (links cells to mask labels by position),
    ``<masks_dir>/<region>_masks.npz`` (see ``export_masks``), ``<image_dir>/<region>.tif`` (page k =
    k-th channel column of the feature table: 02 writes them in the region's own page order). Cells are
    matched by region and x/y. ``channels_dir`` (data_path with the ``<slide>_channelnames.txt`` files): if
    given, the feature table's channels must equal the region's slide file before a page is read.

    Returns one row per organoid: PDO_id, lumen_px, lumen_pieces, lumen_min_px (the region's cut-off
    in pixels), and per marker lumen_mean_, cells_mean_ (over the organoid's cell masks),
    background_ (median of empty glass >= 30 px from any cell), lumen_over_cells_ (raw / raw) and
    lumen_over_cells_minus_bg_ = (lumen - background) / (cells - background); NaN where cells <= background.
    Glass is a lower bound for background: lumen or embedding medium may add autofluorescence.
    Organoids without a lumen get lumen_px 0 and NaN means. ``overlay_dir``: one QC image per region.
    """
    from multiprocessing import Pool
    from pathlib import Path

    markers = list(pdo_settings.get("lumen_markers") or [])
    if not markers:
        raise ValueError("pdo.lumen_markers is empty; nothing to read.")
    if pdo_col not in adata.obs.columns:
        raise KeyError(f"adata.obs has no {pdo_col!r}; run find_pdos first.")
    seg, mdir, idir = Path(segmentation_dir), Path(masks_dir), Path(image_dir)
    if overlay_dir:
        Path(overlay_dir).mkdir(parents=True, exist_ok=True)
    opts = {k: pdo_settings.get(k, d) for k, d in
            (("lumen_min_cells", 1.0), ("lumen_close_px", 6), ("lumen_cell_margin_px", 2))}
    opts.update({"overlay_dir": str(overlay_dir) if overlay_dir else None,
                 "overlay_markers": [m for m in (overlay_markers or []) if m not in markers], "pdo_col": pdo_col,
                 "channels_dir": str(channels_dir) if channels_dir else None})
    opts["overlay_markers"] = markers[:1] + opts["overlay_markers"] if overlay_dir else []

    regions = adata.obs[region_col].astype(str).to_numpy()
    assigned = adata.obs[pdo_col].notna().to_numpy()
    ids = adata.obs[pdo_col].astype(str).to_numpy()
    key = lambda x, y: pd.Index(list(zip(np.round(pd.to_numeric(x).to_numpy(float), 3),
                                         np.round(pd.to_numeric(y).to_numpy(float), 3))))
    jobs = []
    for region in pd.unique(regions[assigned]):
        from phenalizer import segstate     # <region>__<seg_model>_features.csv, or the old name
        paths = {"features": Path(segstate.features_path(seg, region)), "masks": mdir / f"{region}_masks.npz",
                 "image": idir / f"{region}.tif"}
        for kind, p in paths.items():
            if not p.exists():
                raise FileNotFoundError(f"{region}: {kind} file missing: {p}")
        f = pd.read_csv(paths["features"], usecols=["label", x_col, y_col])
        sel = np.flatnonzero(assigned & (regions == region))
        pos = key(f[x_col], f[y_col]).get_indexer(key(adata.obs[x_col].iloc[sel], adata.obs[y_col].iloc[sel]))
        if (pos < 0).any():
            raise ValueError(f"{region}: {(pos < 0).sum()} cells not found in the feature table by position.")
        labels = f["label"].to_numpy()[pos]
        groups = pd.Series(labels).groupby(ids[sel]).apply(list).to_dict()
        jobs.append((region, groups, {k: str(v) for k, v in paths.items()}, markers, opts))
    jobs.sort(key=lambda j: -sum(len(v) for v in j[1].values()))

    if n_jobs and n_jobs > 1:
        with Pool(int(n_jobs)) as pool:
            results = pool.map(_lumen_region, jobs, chunksize=1)
    else:
        results = [_lumen_region(j) for j in jobs]
    table = pd.DataFrame([r for rows in results for r in rows]).sort_values(pdo_col).reset_index(drop=True)
    if verbose:
        has = table["lumen_px"] > 0
        print(f"[pdo] lumen readout: {int(has.sum())} of {len(table)} organoids have a lumen")
    return table
