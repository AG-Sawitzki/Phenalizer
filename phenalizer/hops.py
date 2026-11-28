"""Hop distances between cells on a neighbour graph that does not cross drawn lumens.

Per region:

1. Neighbours = edges of the Delaunay triangulation of the cell centres (``scipy.spatial.Delaunay``).
2. Edges are cut (removed) where the straight segment between two cells
   * passes through the interior of an ``architecture:lumen`` polygon (always; touching the edge is
     not enough), found with an STRtree on the segments;
   * crosses an ``integrity:tear`` line (only with ``cut_tears=True``; off by default);
   * is longer than ``max_edge_px`` (only if set; off by default).
   Every edge keeps the reason it was cut (``lumen``, ``tear``, ``length``; the first that applies, in this order).
3. Multi-source breadth-first search on the kept edges (``scipy.sparse.csgraph``): for every cell the number
   of hops to the nearest target cell. Unreachable cells (no path to any target, or no target in the
   region) get ``-1``: the column stays integer, never NaN.
4. For comparison: the Euclidean distance (px) to the nearest target in the **same integrity piece**
   (``ann_integrity_piece`` from ``phenalizer.annotations``); NaN if the piece has no target or the cell has
   no piece. Pieces are not crossed: a target on the other side of a tear does not count.

Coordinates: centres at (obs x + pixel_center, obs y + pixel_center), the frame of the QuPath polygons
(see ``phenalizer.annotations``). Distances are in full-resolution pixels (0.5044 µm on the PhenoCycler).

Targets (no cell types in the files yet):
* ``lining_cells``: centroid within ``within_px`` of a lumen edge;
* ``marker_positive``: one marker above a threshold (asinh levels, ``layers["asinh"]``).

Needs numpy, pandas, scipy, shapely (matplotlib for the figure); no SPACEc, TensorFlow or DeepCell.
"""
import numpy as np
import pandas as pd
import shapely
from scipy import sparse
from scipy.sparse import csgraph
from scipy.spatial import Delaunay, cKDTree

PIXEL_CENTER = 0.5
UNREACHABLE = -1
EDGE_COLUMNS = ["unique_region", "i", "j", "cell_i", "cell_j", "length_px", "cut", "reason"]


# ---------------------------------------------------------------------------------------------- graph

def delaunay_edges(x, y):
    """Unique undirected edges (i < j) of the Delaunay triangulation; (0, 2) array if < 3 cells or collinear."""
    n = len(x)
    if n < 2:
        return np.zeros((0, 2), dtype=np.int64)
    if n == 2:
        return np.array([[0, 1]], dtype=np.int64)
    pts = np.column_stack([x, y]).astype(float)
    try:
        tri = Delaunay(pts)
    except Exception:            # all points collinear: chain them in order along the line
        order = np.lexsort((pts[:, 1], pts[:, 0]))
        e = np.column_stack([order[:-1], order[1:]])
        return np.sort(e, axis=1).astype(np.int64)
    s = tri.simplices
    e = np.vstack([s[:, [0, 1]], s[:, [1, 2]], s[:, [0, 2]]])
    e = np.sort(e, axis=1)
    return np.unique(e, axis=0).astype(np.int64)


def _segments(x, y, edges):
    a = np.column_stack([x[edges[:, 0]], y[edges[:, 0]]])
    b = np.column_stack([x[edges[:, 1]], y[edges[:, 1]]])
    return shapely.linestrings(np.stack([a, b], axis=1))


def _crosses_interior(segs, geoms):
    """Bool per segment: the segment meets the interior of any of ``geoms`` (polygons)."""
    out = np.zeros(len(segs), dtype=bool)
    geoms = [g for g in geoms if g is not None and not g.is_empty]
    if not len(segs) or not geoms:
        return out
    tree = shapely.STRtree(segs)
    for g in geoms:
        shapely.prepare(g)
        cand = tree.query(g, predicate="intersects")
        if len(cand):
            # DE-9IM: interior of the segment meets the interior of the polygon
            hit = shapely.relate_pattern(segs[cand], g, "T********")
            out[cand[hit]] = True
    return out


def _crosses_lines(segs, lines):
    out = np.zeros(len(segs), dtype=bool)
    lines = [g for g in lines if g is not None and not g.is_empty]
    if not len(segs) or not lines:
        return out
    tree = shapely.STRtree(segs)
    for g in lines:
        cand = tree.query(g, predicate="intersects")
        out[cand] = True
    return out


def region_graph(x, y, lumens=(), tears=(), cut_tears=False, max_edge_px=None):
    """Delaunay edges of one region with the cut reason per edge.

    Returns (edges (m, 2) int, length (m,), reason (m,) object: '' = kept, 'lumen', 'tear', 'length').
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    edges = delaunay_edges(x, y)
    length = np.hypot(x[edges[:, 0]] - x[edges[:, 1]], y[edges[:, 0]] - y[edges[:, 1]]) if len(edges) else np.zeros(0)
    reason = np.full(len(edges), "", dtype=object)
    if len(edges):
        segs = _segments(x, y, edges)
        cut = _crosses_interior(segs, list(lumens))
        reason[cut] = "lumen"
        if cut_tears:
            c = _crosses_lines(segs, list(tears)) & (reason == "")
            reason[c] = "tear"
        if max_edge_px is not None:
            c = (length > float(max_edge_px)) & (reason == "")
            reason[c] = "length"
    return edges, length, reason


def hops_to_targets(n, edges, keep, targets):
    """Hops from every node to the nearest target over the kept edges (multi-source BFS); -1 = unreachable."""
    targets = np.asarray(targets, dtype=bool)
    hops = np.full(n, UNREACHABLE, dtype=np.int64)
    if n == 0 or not targets.any():
        return hops
    e = edges[keep]
    # one extra node (index n) joined to all targets: hops = distance from it - 1
    t = np.flatnonzero(targets)
    rows = np.concatenate([e[:, 0], e[:, 1], np.full(len(t), n), t])
    cols = np.concatenate([e[:, 1], e[:, 0], t, np.full(len(t), n)])
    g = sparse.csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n + 1, n + 1))
    d = csgraph.shortest_path(g, method="D", unweighted=True, directed=False, indices=n)
    d = d[:n]
    ok = np.isfinite(d)
    hops[ok] = (d[ok] - 1).astype(np.int64)
    return hops


def euclidean_within_piece(x, y, targets, piece):
    """Distance to the nearest target in the same piece (NaN: no target in the piece, or no piece)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    targets = np.asarray(targets, dtype=bool)
    piece = pd.Series(piece).astype(object).to_numpy()
    out = np.full(len(x), np.nan)
    has = np.array([p is not None and p == p for p in piece])        # p == p: not NaN
    for p in pd.unique(piece[has]):
        m = has & (piece == p)
        tm = m & targets
        if not tm.any():
            continue
        tree = cKDTree(np.column_stack([x[tm], y[tm]]))
        d, _ = tree.query(np.column_stack([x[m], y[m]]))
        out[m] = d
    return out


# -------------------------------------------------------------------------------------------- targets

def lining_cells(x, y, lumens, within_px):
    """Cells whose centre lies within ``within_px`` of the edge of any lumen polygon (either side)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    out = np.zeros(len(x), dtype=bool)
    lumens = [g for g in lumens if g is not None and not g.is_empty]
    if not lumens or not len(x):
        return out
    edge = shapely.union_all([g.boundary for g in lumens])
    pts = shapely.points(x, y)
    tree = shapely.STRtree(pts)
    cand = tree.query(edge, predicate="dwithin", distance=float(within_px))
    out[cand] = True
    return out


def marker_positive(values, threshold):
    """Cells with ``values`` > ``threshold`` (values: one marker's asinh level per cell)."""
    v = np.asarray(values, float)
    return np.nan_to_num(v, nan=-np.inf) > float(threshold)


# ----------------------------------------------------------------------------------------- whole data

def compute_hops(obs, polygons, targets, region_col="unique_region", x_col="x", y_col="y",
                 piece_col="ann_integrity_piece", cut_tears=False, max_edge_px=None,
                 pixel_center=PIXEL_CENTER):
    """Hop counts and within-piece Euclidean distances for several target sets, region by region.

    Parameters
    ----------
    obs : DataFrame with region, x, y (and ``piece_col`` for the Euclidean distance; without it each
        region counts as one piece, reported in the warnings).
    polygons : polygon table from ``phenalizer.annotations.read_annotations`` (lumens, tears).
    targets : dict name -> bool array over the cells of ``obs``.

    Returns
    -------
    columns : DataFrame indexed like ``obs``: ``hops_to_<name>`` (int, -1 unreachable) and
        ``dist_to_<name>_px`` (float, NaN across pieces / no target).
    edges : DataFrame (``EDGE_COLUMNS``), all regions; ``cut`` True for removed edges.
    report : dict (per region: cells, edges, cut per reason, per target: n targets, unreachable).
    """
    n = len(obs)
    reg = obs[region_col].astype(str).to_numpy()
    X = obs[x_col].to_numpy(float) + pixel_center
    Y = obs[y_col].to_numpy(float) + pixel_center
    names = obs.index.astype(str).to_numpy()
    warnings = []
    if piece_col in obs:
        piece = obs[piece_col].astype(object).where(obs[piece_col].notna(), None).to_numpy()
    else:
        piece = reg.astype(object)
        warnings.append(f"obs has no {piece_col!r}: each region counts as one piece for the Euclidean distance")
    targets = {k: np.asarray(v, dtype=bool) for k, v in targets.items()}
    for k, v in targets.items():
        if len(v) != n:
            raise ValueError(f"target {k!r}: {len(v)} values for {n} cells")

    hops = {k: np.full(n, UNREACHABLE, dtype=np.int64) for k in targets}
    dist = {k: np.full(n, np.nan) for k in targets}
    edge_tables, per_region = [], []
    for r in pd.unique(reg):
        idx = np.flatnonzero(reg == r)
        rp = polygons[polygons["unique_region"] == r] if len(polygons) else polygons
        lumens = list(rp.loc[(rp["layer"] == "architecture") & (rp["label"] == "lumen"), "geometry"]) if len(rp) else []
        tears = list(rp.loc[(rp["layer"] == "integrity") & (rp["label"] == "tear"), "geometry"]) if len(rp) else []
        x, y = X[idx], Y[idx]
        edges, length, reason = region_graph(x, y, lumens, tears, cut_tears=cut_tears, max_edge_px=max_edge_px)
        keep = reason == ""
        row = {"unique_region": r, "n_cells": int(len(idx)), "n_lumens": len(lumens), "n_tears": len(tears),
               "n_edges": int(len(edges)), "n_cut_lumen": int((reason == "lumen").sum()),
               "n_cut_tear": int((reason == "tear").sum()), "n_cut_length": int((reason == "length").sum()),
               "n_isolated_cells": int(len(idx) - len(np.unique(edges[keep]))) if len(idx) else 0}
        for k, t in targets.items():
            tr = t[idx]
            h = hops_to_targets(len(idx), edges, keep, tr)
            hops[k][idx] = h
            dist[k][idx] = euclidean_within_piece(x, y, tr, piece[idx])
            row[f"n_targets_{k}"] = int(tr.sum())
            row[f"n_unreachable_{k}"] = int((h == UNREACHABLE).sum())
            if tr.any() and row[f"n_unreachable_{k}"]:
                warnings.append(f"{r}: {row[f'n_unreachable_{k}']} cell(s) cannot reach a {k} target")
        per_region.append(row)
        edge_tables.append(pd.DataFrame({
            "unique_region": r, "i": idx[edges[:, 0]] if len(edges) else [], "j": idx[edges[:, 1]] if len(edges) else [],
            "cell_i": names[idx[edges[:, 0]]] if len(edges) else [], "cell_j": names[idx[edges[:, 1]]] if len(edges) else [],
            "length_px": length, "cut": ~keep, "reason": reason}, columns=EDGE_COLUMNS))

    cols = {}
    for k in targets:
        cols[f"hops_to_{k}"] = hops[k]
        cols[f"dist_to_{k}_px"] = dist[k]
    columns = pd.DataFrame(cols, index=obs.index)
    edges_df = pd.concat(edge_tables, ignore_index=True) if edge_tables else pd.DataFrame(columns=EDGE_COLUMNS)
    report = {"per_region": per_region, "warnings": warnings,
              "parameters": {"cut_tears": bool(cut_tears), "max_edge_px": max_edge_px, "pixel_center": pixel_center,
                             "graph": "Delaunay on cell centres; edges through a lumen interior are cut"}}
    return columns, edges_df, report


# --------------------------------------------------------------------------------------------- figure

def qc_figure(region, obs, columns, edges, polygons, target, out_path, image_path=None,
              pixel_center=PIXEL_CENTER, title=None):
    """PNG: triangulation (kept grey, cut red), lumen outlines, cells coloured by hops to ``target``.

    Left: the graph (with DAPI if ``image_path``); right: hops (unreachable black, targets ringed).
    """
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    from phenalizer.annotations import read_dapi_preview, _outline, CLASS_COLORS, _rgb

    m = (obs["unique_region"].astype(str) == region).to_numpy()
    x = obs["x"].to_numpy(float) + pixel_center
    y = obs["y"].to_numpy(float) + pixel_center
    e = edges[edges["unique_region"] == region]
    rp = polygons[polygons["unique_region"] == region] if len(polygons) else polygons
    lumens = list(rp.loc[rp["label"] == "lumen", "geometry"]) if len(rp) else []
    h = columns[f"hops_to_{target}"].to_numpy()
    img = None
    if image_path and os.path.exists(image_path):
        img, sc = read_dapi_preview(image_path)
        H, W = img.shape[0] * sc, img.shape[1] * sc
    else:
        W, H = x[m].max() + 20, y[m].max() + 20

    fig, axes = plt.subplots(1, 2, figsize=(18, 9 * H / W + 1), constrained_layout=True)
    for ax in axes:
        if img is not None:
            lo, hi = np.percentile(img, [1, 99.5])
            ax.imshow(np.clip((img - lo) / max(hi - lo, 1e-9), 0, 1), cmap="gray", extent=(0, W, H, 0),
                      alpha=0.6 if ax is axes[0] else 0.25)
        for g in lumens:
            _outline(ax, g, color=_rgb(CLASS_COLORS["architecture:lumen"]), lw=0.8)
        ax.set_xlim(0, W)
        ax.set_ylim(H, 0)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])

    i, j, cut = e["i"].to_numpy(), e["j"].to_numpy(), e["cut"].to_numpy(bool)
    seg = np.stack([np.column_stack([x[i], y[i]]), np.column_stack([x[j], y[j]])], axis=1)
    ax = axes[0]
    ax.add_collection(LineCollection(seg[~cut], colors=[(0.55, 0.55, 0.55)], linewidths=0.25))
    ax.add_collection(LineCollection(seg[cut], colors=["#EA5451"], linewidths=0.6))
    ax.scatter(x[m], y[m], s=1, color="#003754", lw=0)
    ax.legend(handles=[Line2D([], [], color=(0.55, 0.55, 0.55), label=f"kept edges ({(~cut).sum()})"),
                       Line2D([], [], color="#EA5451", label=f"cut edges ({cut.sum()})"),
                       Line2D([], [], color=_rgb(CLASS_COLORS["architecture:lumen"]),
                              label=f"lumen ({sum(len(getattr(g, 'geoms', [g])) for g in lumens)} areas)")],
              loc="upper left", fontsize=8, framealpha=0.85)
    ax.set_title("Delaunay graph; edges through a lumen cut")

    ax = axes[1]
    hm = h[m]
    reach = hm >= 0
    xm, ym = x[m], y[m]
    sca = ax.scatter(xm[reach], ym[reach], s=2, c=hm[reach], cmap="viridis", lw=0)
    ax.scatter(xm[~reach], ym[~reach], s=2, color="black", lw=0)
    tcol = f"hops_to_{target}"
    is_t = hm == 0
    ax.scatter(xm[is_t], ym[is_t], s=6, facecolors="none", edgecolors="#EA5451", lw=0.4)
    fig.colorbar(sca, ax=ax, shrink=0.6, label="hops")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="#EA5451",
                              label=f"targets ({is_t.sum()})"),
                       Line2D([], [], marker="o", ls="", color="black", label=f"unreachable ({(~reach).sum()})")],
              loc="upper left", fontsize=8, framealpha=0.85)
    ax.set_title(tcol)
    fig.suptitle(title or region, fontsize=11)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=110)
    plt.close(fig)
    return out_path
