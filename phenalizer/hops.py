"""Hop distances between cells on a neighbour graph that does not cross drawn lumens.

Per region:

1. Neighbours = edges of the Delaunay triangulation of the cell centres (``scipy.spatial.Delaunay``).
2. Edges are cut (removed) where the straight segment between two cells
   * passes through the interior of a polygon of a cut class (default ``architecture:lumen``; a project's
     qupath_classes.csv marks them with ``cut_graph: yes``, e.g. airway and vessel lumens); touching the
     edge is not enough; found with an STRtree on the segments;
   * passes through the interior of an ``exclude`` area (artifacts; reason ``exclude``): the cells in such
     areas are dropped first (``ann_exclude`` or centroid in the area), so paths go around the area as
     around a lumen (``drop_excluded=False``: cells and areas are treated like any other);
   * crosses an ``integrity:tear`` line (only with ``cut_tears=True``; off by default);
   * is longer than ``max_edge_px`` (only if set; off by default).
   Every edge keeps the reason it was cut (``lumen``, ``exclude``, ``tear``, ``length``; the first that applies,
   in this order).
3. Multi-source breadth-first search on the kept edges (``scipy.sparse.csgraph``): for every cell the number
   of hops to the nearest target cell. Unreachable cells (no path to any target, or no target in the
   region) get ``-1``, excluded cells ``-2``: the column stays integer, never NaN.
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
EXCLUDED = -2          # cell in an exclude area (not in the graph, never a target or a type)
DEFAULT_CUT_CLASSES = (("architecture", "lumen"),)   # project schemes set their own (cut_graph: yes)
# Layers lowest in the hierarchy (computed masks, tools/background_mask.py): they count only where no other area
# annotation lies, and they never cut an edge that crosses a tear line (the graph stays whole across tears).
SUBORDINATE_LAYERS = ("background",)


def cut_geometries(polygons, region, cut_classes=DEFAULT_CUT_CLASSES):
    """Polygons of ``region`` whose (layer, label) is in ``cut_classes``: areas the graph must not cross."""
    if not len(polygons):
        return []
    keys = {tuple(k) for k in cut_classes}
    rp = polygons[polygons["unique_region"] == region]
    m = [(l, b) in keys for l, b in zip(rp["layer"], rp["label"])]
    return list(rp.loc[m, "geometry"])


def region_cut_areas(polygons, region, cut_classes=DEFAULT_CUT_CLASSES):
    """(lumens, background) of ``region``: the cut areas, split into ordinary ones and those of
    ``SUBORDINATE_LAYERS``; the latter minus every other area annotation of the region (cut or not)."""
    if not len(polygons):
        return [], []
    keys = {tuple(k) for k in cut_classes}
    rp = polygons[polygons["unique_region"] == region]
    is_cut = np.array([(l, b) in keys for l, b in zip(rp["layer"], rp["label"])], dtype=bool)
    is_sub = rp["layer"].isin(SUBORDINATE_LAYERS).to_numpy(bool)
    is_area = np.array([g is not None and g.geom_type in ("Polygon", "MultiPolygon") for g in rp["geometry"]], dtype=bool)
    lumens = list(rp.loc[is_cut & ~is_sub, "geometry"])
    background = list(rp.loc[is_cut & is_sub & is_area, "geometry"])
    others = list(rp.loc[is_area & ~is_sub, "geometry"])
    if background and others:
        u = shapely.union_all(others)
        background = [g.difference(u) for g in background]
    return lumens, [g for g in background if not g.is_empty]


def exclude_geometries(polygons, region):
    """Polygons of the ``exclude`` layer (any label) of ``region``."""
    if not len(polygons):
        return []
    rp = polygons[(polygons["unique_region"] == region) & (polygons["layer"] == "exclude")]
    return [g for g in rp["geometry"] if g.geom_type in ("Polygon", "MultiPolygon")]


def excluded_cells(obs, polygons, region_col="unique_region", x_col="x", y_col="y", exclude_col="ann_exclude",
                   pixel_center=PIXEL_CENTER):
    """Bool per cell: ``obs[exclude_col]`` is True, or the centre lies in an exclude area (edge counts as inside)."""
    out = np.zeros(len(obs), dtype=bool)
    if exclude_col in obs:
        out |= obs[exclude_col].astype("boolean").fillna(False).to_numpy(bool)
    reg = obs[region_col].astype(str).to_numpy()
    X = obs[x_col].to_numpy(float) + pixel_center
    Y = obs[y_col].to_numpy(float) + pixel_center
    for r in pd.unique(reg):
        geoms = exclude_geometries(polygons, r)
        if not geoms:
            continue
        m = np.flatnonzero(reg == r)
        u = shapely.union_all(geoms)
        out[m] |= shapely.intersects_xy(u, X[m], Y[m])
    return out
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


def region_graph(x, y, lumens=(), tears=(), cut_tears=False, max_edge_px=None, excluded_areas=(), background=()):
    """Delaunay edges of one region with the cut reason per edge.

    ``background``: areas lowest in the hierarchy (``region_cut_areas``); they cut an edge only if the edge does
    not cross a tear line (with or without ``cut_tears``).
    Returns (edges (m, 2) int, length (m,), reason (m,) object: '' = kept, 'lumen', 'exclude', 'background',
    'tear', 'length').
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
        c = _crosses_interior(segs, list(excluded_areas)) & (reason == "")
        reason[c] = "exclude"
        if len(background):
            c = _crosses_interior(segs, list(background)) & (reason == "")
            if len(tears):
                c &= ~_crosses_lines(segs, list(tears))
            reason[c] = "background"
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


def _search_graph(n, edges, keep, targets):
    """Adjacency (n + 1 nodes, node n joined to all targets) for the multi-source search."""
    e = edges[keep]
    t = np.flatnonzero(targets)
    rows = np.concatenate([e[:, 0], e[:, 1], np.full(len(t), n), t])
    cols = np.concatenate([e[:, 1], e[:, 0], t, np.full(len(t), n)])
    return sparse.csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n + 1, n + 1))


def hops_and_paths(n, edges, keep, targets):
    """Like ``hops_to_targets``, plus the predecessor of every node on its shortest path to the nearest
    target (``-1`` at a target or for unreachable nodes). Follow ``pred`` from a cell to walk the path."""
    targets = np.asarray(targets, dtype=bool)
    hops = np.full(n, UNREACHABLE, dtype=np.int64)
    pred = np.full(n, -1, dtype=np.int64)
    if n == 0 or not targets.any():
        return hops, pred
    d, p = csgraph.shortest_path(_search_graph(n, edges, keep, targets), method="D", unweighted=True,
                                 directed=False, indices=n, return_predecessors=True)
    d, p = d[:n], p[:n]
    ok = np.isfinite(d)
    hops[ok] = (d[ok] - 1).astype(np.int64)
    p = p.astype(np.int64)
    p[(p == n) | (p < 0)] = -1
    pred[ok] = p[ok]
    return hops, pred


def walk_path(pred, start, max_len=100000):
    """Node indices from ``start`` to its nearest target, following ``pred``."""
    path = [int(start)]
    while pred[path[-1]] >= 0 and len(path) < max_len:
        path.append(int(pred[path[-1]]))
    return path


def type_pair_hops(n, edges, keep, labels, types=None, n_perm=0, seed=0, min_cells=1):
    """Hops from every cell of type A to the nearest cell of type B, for all pairs (A, B), in one region.

    One multi-source search per target type B (cost: number of types x one graph traversal). Within a type
    (A = B) the cell itself is excluded: hops to the nearest *other* cell of the type.
    With ``n_perm`` > 0 the labels are shuffled within the region (graph fixed) ``n_perm`` times and the
    observed **mean** hops (hops are small integers; the median is too coarse) is compared with the shuffles:
    ``perm_mean``, ``perm_sd``, ``perm_p_closer`` = (1 + #shuffles with mean <= observed) / (n_perm + 1)
    (small: A closer to B than chance) and ``perm_p_farther`` (the other side). Descriptive, per region;
    formal tests across regions/samples belong in R.

    Returns a DataFrame: type_a, type_b, n_a, n_b, n_reachable, frac_reachable, median_hops, mean_hops,
    q25_hops, q75_hops (stats over the reachable A cells), plus the permutation columns.
    """
    labels = pd.Series(labels).astype(object).where(pd.Series(labels).notna(), None).to_numpy()
    if types is None:
        types = sorted({t for t in labels if t is not None})
    types = [t for t in types if (labels == t).sum() >= min_cells]

    def stats(lab):
        out = {}
        for b in types:
            tb = lab == b
            if not tb.any():
                continue
            h = hops_to_targets(n, edges, keep, tb)
            h_self = _hops_to_other(n, edges, keep, tb)       # A = B: nearest other cell of the type
            for a in types:
                ia = lab == a
                if ia.any():
                    out[(a, b)] = (h_self if a == b else h)[ia]
        return out

    obs_stats = stats(labels)
    rows = []
    for (a, b), v in obs_stats.items():
        r = v[v >= 0]
        rows.append({"type_a": a, "type_b": b, "n_a": int(len(v)), "n_b": int((labels == b).sum()),
                     "n_reachable": int(len(r)), "frac_reachable": float(len(r) / len(v)) if len(v) else np.nan,
                     "median_hops": float(np.median(r)) if len(r) else np.nan,
                     "mean_hops": float(r.mean()) if len(r) else np.nan,
                     "q25_hops": float(np.quantile(r, 0.25)) if len(r) else np.nan,
                     "q75_hops": float(np.quantile(r, 0.75)) if len(r) else np.nan})
    df = pd.DataFrame(rows)
    if n_perm and len(df):
        rng = np.random.default_rng(seed)
        perm = {k: [] for k in obs_stats}
        for _ in range(int(n_perm)):
            st = stats(rng.permutation(labels))
            for k in perm:
                v = st.get(k)
                r = v[v >= 0] if v is not None else np.array([])
                perm[k].append(r.mean() if len(r) else np.nan)
        pm = {k: np.asarray(v, float) for k, v in perm.items()}
        keys = list(zip(df.type_a, df.type_b))
        obs_mean = df["mean_hops"].to_numpy(float)
        df["perm_mean"] = [np.nanmean(pm[k]) if np.isfinite(pm[k]).any() else np.nan for k in keys]
        df["perm_sd"] = [np.nanstd(pm[k]) if np.isfinite(pm[k]).any() else np.nan for k in keys]
        ok = [pm[k][np.isfinite(pm[k])] for k in keys]
        df["perm_p_closer"] = [(1 + (o <= m).sum()) / (len(o) + 1) if np.isfinite(m) and len(o) else np.nan
                               for o, m in zip(ok, obs_mean)]
        df["perm_p_farther"] = [(1 + (o >= m).sum()) / (len(o) + 1) if np.isfinite(m) and len(o) else np.nan
                                for o, m in zip(ok, obs_mean)]
        df["n_perm"] = int(n_perm)
    return df


def _hops_to_other(n, edges, keep, targets):
    """Hops from each target cell to the nearest OTHER target cell (-1 if none is reachable).

    One multi-source search labels every node with its nearest target (``src``). The nearest other target
    of t is then reached over an edge (u, v) with src[u] = t and src[v] != t, at hop[u] + 1 + hop[v];
    the minimum over such edges is exact (the first label change on a shortest path from t to its nearest
    other target is such an edge). Non-target cells get their hops to the nearest target.
    """
    targets = np.asarray(targets, dtype=bool)
    h = np.full(n, UNREACHABLE, dtype=np.int64)
    if n == 0 or not targets.any():
        return h
    g = _search_graph(n, edges, keep, targets)
    d, p = csgraph.shortest_path(g, method="D", unweighted=True, directed=False, indices=n, return_predecessors=True)
    d = d[:n]
    p = p[:n].astype(np.int64)
    # nearest target id per node: follow predecessors to the target (the node whose predecessor is n)
    src = np.full(n, -1, dtype=np.int64)
    order = np.argsort(d)
    for v in order:
        if not np.isfinite(d[v]):
            break
        src[v] = v if p[v] == n else src[p[v]]
    hop = np.where(np.isfinite(d), d - 1, np.inf)
    out = np.where(np.isfinite(hop), hop, np.inf).astype(float)
    # for target cells: the nearest other target is reached through an edge (u, v) whose ends have
    # different sources: dist = hop[u] + 1 + hop[v] from src[u] to src[v]
    e = edges[keep]
    best = np.full(n, np.inf)
    if len(e):
        u, v = e[:, 0], e[:, 1]
        ok = (src[u] >= 0) & (src[v] >= 0) & (src[u] != src[v])
        L = hop[u[ok]] + 1 + hop[v[ok]]
        np.minimum.at(best, src[u[ok]], L)
        np.minimum.at(best, src[v[ok]], L)
    out[targets] = best[targets]
    res = np.full(n, UNREACHABLE, dtype=np.int64)
    fin = np.isfinite(out)
    res[fin] = out[fin].astype(np.int64)
    return res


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
                 pixel_center=PIXEL_CENTER, cut_classes=DEFAULT_CUT_CLASSES, drop_excluded=True,
                 exclude_col="ann_exclude"):
    """Hop counts and within-piece Euclidean distances for several target sets, region by region.

    With ``drop_excluded`` (default) cells in exclude areas (``excluded_cells``) are left out of the graph and
    get ``EXCLUDED`` (-2) / NaN; the exclude areas cut edges like lumens (reason ``exclude``).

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

    excl = excluded_cells(obs, polygons, region_col, x_col, y_col, exclude_col, pixel_center) if drop_excluded \
        else np.zeros(n, dtype=bool)
    hops = {k: np.where(excl, EXCLUDED, UNREACHABLE).astype(np.int64) for k in targets}
    dist = {k: np.full(n, np.nan) for k in targets}
    edge_tables, per_region = [], []
    for r in pd.unique(reg):
        idx_all = np.flatnonzero(reg == r)
        idx = idx_all[~excl[idx_all]]
        rp = polygons[polygons["unique_region"] == r] if len(polygons) else polygons
        lumens, bg_areas = region_cut_areas(polygons, r, cut_classes)
        ex_areas = exclude_geometries(polygons, r) if drop_excluded else []
        tears = list(rp.loc[(rp["layer"] == "integrity") & (rp["label"] == "tear"), "geometry"]) if len(rp) else []
        x, y = X[idx], Y[idx]
        edges, length, reason = region_graph(x, y, lumens, tears, cut_tears=cut_tears, max_edge_px=max_edge_px,
                                             excluded_areas=ex_areas, background=bg_areas)
        keep = reason == ""
        row = {"unique_region": r, "n_cells": int(len(idx)), "n_excluded": int(len(idx_all) - len(idx)),
               "n_lumens": len(lumens), "n_exclude_areas": len(ex_areas), "n_tears": len(tears),
               "n_edges": int(len(edges)), "n_cut_lumen": int((reason == "lumen").sum()),
               "n_cut_exclude": int((reason == "exclude").sum()),
               "n_background_areas": len(bg_areas), "n_cut_background": int((reason == "background").sum()),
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
                             "cut_classes": [f"{l}:{b}" for l, b in cut_classes],
                             "drop_excluded": bool(drop_excluded), "n_excluded": int(excl.sum()),
                             "graph": "Delaunay on cell centres; edges through a lumen interior are cut"}}
    return columns, edges_df, report


def type_pairs_by_region(obs, polygons, type_col, region_col="unique_region", x_col="x", y_col="y",
                         cut_tears=False, max_edge_px=None, n_perm=0, seed=0, min_cells=1,
                         pixel_center=PIXEL_CENTER, cut_classes=DEFAULT_CUT_CLASSES, drop_excluded=True,
                         exclude_col="ann_exclude"):
    """``type_pair_hops`` for every region (graph as in ``compute_hops``). One row per region and (A, B).

    Excluded cells (``drop_excluded``) are not in the graph, not counted as any type and not shuffled.

    The region is the unit: compare regions or samples in R, never pool cells across regions.
    """
    reg = obs[region_col].astype(str).to_numpy()
    X = obs[x_col].to_numpy(float) + pixel_center
    Y = obs[y_col].to_numpy(float) + pixel_center
    lab = obs[type_col].astype(object).where(obs[type_col].notna(), None).to_numpy()
    excl = excluded_cells(obs, polygons, region_col, x_col, y_col, exclude_col, pixel_center) if drop_excluded \
        else np.zeros(len(obs), dtype=bool)
    types = sorted({t for t, e in zip(lab, excl) if t is not None and not e})
    out = []
    for r in pd.unique(reg):
        idx = np.flatnonzero((reg == r) & ~excl)
        rp = polygons[polygons["unique_region"] == r] if len(polygons) else polygons
        lumens, bg_areas = region_cut_areas(polygons, r, cut_classes)
        ex_areas = exclude_geometries(polygons, r) if drop_excluded else []
        tears = list(rp.loc[(rp["layer"] == "integrity") & (rp["label"] == "tear"), "geometry"]) if len(rp) else []
        edges, _, reason = region_graph(X[idx], Y[idx], lumens, tears, cut_tears=cut_tears, max_edge_px=max_edge_px,
                                        excluded_areas=ex_areas, background=bg_areas)
        df = type_pair_hops(len(idx), edges, reason == "", lab[idx], types=types, n_perm=n_perm,
                            seed=seed, min_cells=min_cells)
        df.insert(0, "unique_region", r)
        out.append(df)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def type_pair_figure(table, region, out_path, value="median_hops", title=None):
    """Heatmap of ``value`` (rows: from type A, columns: to type B) for one region; with label shuffles
    also log2(observed mean hops / shuffled mean hops) (blue: closer than chance, red: farther)."""
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = table[table["unique_region"] == region].copy()
    has_perm = "perm_mean" in t and t["perm_mean"].notna().any()
    if has_perm:
        t["log2_obs_vs_shuffled"] = np.log2(t["mean_hops"] / t["perm_mean"])
    panels = [(value, "viridis_r", value.replace("_", " "), None)]
    if has_perm:
        panels.append(("log2_obs_vs_shuffled", "RdBu_r", "log2(mean hops / shuffled)", 1.0))
    n = t.drop_duplicates("type_a").set_index("type_a")["n_a"]
    k = t["type_b"].nunique()
    fig, axes = plt.subplots(1, len(panels), figsize=(len(panels) * (1.6 + 0.55 * k), 1.6 + 0.5 * t["type_a"].nunique()),
                             constrained_layout=True, squeeze=False)
    for ax, (col, cmap, lab, lim) in zip(axes[0], panels):
        m = t.pivot(index="type_a", columns="type_b", values=col)
        arr = m.to_numpy(float)
        kw = {"vmin": -lim, "vmax": lim} if lim else {}
        im = ax.imshow(arr, cmap=cmap, **kw)
        mid = np.nanmedian(arr) if np.isfinite(arr).any() else 0
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = arr[i, j]
                txt = "" if not np.isfinite(v) else (f"{v:.0f}" if lim is None else f"{v:+.1f}")
                dark = np.isfinite(v) and ((v > mid) if lim is None else abs(v) > 0.6 * lim)
                ax.text(j, i, txt, ha="center", va="center", fontsize=7, color="white" if dark else "black")
        ax.set_xticks(range(m.shape[1]), m.columns, rotation=60, ha="right", fontsize=8)
        ax.set_yticks(range(m.shape[0]), [f"{a} ({n.get(a, 0)})" for a in m.index], fontsize=8)
        ax.set_xlabel("to nearest cell of type B")
        ax.set_ylabel("from cells of type A (n)")
        fig.colorbar(im, ax=ax, shrink=0.7, label=lab)
    fig.suptitle(title or region, fontsize=9)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=120)
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------------------------- figure

def qc_figure(region, obs, columns, edges, polygons, target, out_path, image_path=None,
              pixel_center=PIXEL_CENTER, title=None, cut_classes=DEFAULT_CUT_CLASSES):
    """PNG: triangulation (kept grey, cut red), lumen outlines, cells coloured by hops to ``target``.

    Left: the graph (with DAPI if ``image_path``); right: hops (unreachable black, targets ringed).
    """
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    from phenalizer.annotations import read_dapi_preview, _outline, _rgb
    CUT_COLOR = (0, 200, 255)

    m = (obs["unique_region"].astype(str) == region).to_numpy()
    x = obs["x"].to_numpy(float) + pixel_center
    y = obs["y"].to_numpy(float) + pixel_center
    e = edges[edges["unique_region"] == region]
    rp = polygons[polygons["unique_region"] == region] if len(polygons) else polygons
    lumens, bg_areas = region_cut_areas(polygons, region, cut_classes)
    ex_areas = exclude_geometries(polygons, region)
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
            _outline(ax, g, color=_rgb(CUT_COLOR), lw=0.8)
        for g in ex_areas:
            _outline(ax, g, color=(0.5, 0.5, 0.5), lw=0.8)
        for g in bg_areas:
            _outline(ax, g, color=(0.0, 0.604, 0.663), lw=0.4)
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
    handles = [Line2D([], [], color=(0.55, 0.55, 0.55), label=f"kept edges ({(~cut).sum()})"),
               Line2D([], [], color="#EA5451", label=f"cut edges ({cut.sum()})"),
               Line2D([], [], color=_rgb(CUT_COLOR),
                      label=f"cut areas ({sum(len(getattr(g, 'geoms', [g])) for g in lumens)})")]
    if bg_areas:
        handles.append(Line2D([], [], color=(0.0, 0.604, 0.663), label="background (not across tears)"))
    if ex_areas:
        handles.append(Line2D([], [], color=(0.5, 0.5, 0.5),
                              label=f"exclude areas ({sum(len(getattr(g, 'geoms', [g])) for g in ex_areas)})"))
    ax.legend(handles=handles,
              loc="upper left", fontsize=8, framealpha=0.85)
    ax.set_title("Delaunay graph; edges through cut areas (" + ", ".join(f"{l}:{b}" for l, b in cut_classes) + ") removed")

    ax = axes[1]
    hm = h[m]
    reach = hm >= 0
    xm, ym = x[m], y[m]
    unreach, excluded = hm == UNREACHABLE, hm == EXCLUDED
    # hops are whole numbers: one colour band per value (BoundaryNorm), ticks on the integers
    from matplotlib.colors import BoundaryNorm
    hmax = int(hm[reach].max()) if reach.any() else 0
    cmap = plt.get_cmap("viridis", hmax + 1)
    norm = BoundaryNorm(np.arange(-0.5, hmax + 1.5), cmap.N)
    sca = ax.scatter(xm[reach], ym[reach], s=2, c=hm[reach], cmap=cmap, norm=norm, lw=0)
    ax.scatter(xm[unreach], ym[unreach], s=2, color="black", lw=0)
    ax.scatter(xm[excluded], ym[excluded], s=4, marker="x", color=(0.45, 0.45, 0.45), lw=0.4)
    tcol = f"hops_to_{target}"
    is_t = hm == 0
    ax.scatter(xm[is_t], ym[is_t], s=6, facecolors="none", edgecolors="#EA5451", lw=0.4)
    step = max(1, int(np.ceil((hmax + 1) / 25)))              # at most ~25 labels
    fig.colorbar(sca, ax=ax, shrink=0.6, label="hops", ticks=np.arange(0, hmax + 1, step))
    ax.legend(handles=[Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="#EA5451",
                              label=f"targets ({is_t.sum()})"),
                       Line2D([], [], marker="o", ls="", color="black", label=f"unreachable ({unreach.sum()})")]
              + ([Line2D([], [], marker="x", ls="", color=(0.45, 0.45, 0.45), label=f"excluded ({excluded.sum()})")]
                 if excluded.any() else []),
              loc="upper left", fontsize=8, framealpha=0.85)
    ax.set_title(tcol)
    fig.suptitle(title or region, fontsize=11)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=110)
    plt.close(fig)
    return out_path
