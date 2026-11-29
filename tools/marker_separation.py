#!/usr/bin/env python3
"""Marker separation survey: pixel level (antibody) vs cell level (segmentation / per-cell feature).

Two steps, so that the heavy part runs once per region and the analysis can be repeated:

  extract   per region, one pass over the channel pages: per-cell raw features of every variant
            (phenalizer.separation.VARIANTS), a random sample of tissue and glass pixels (2x downsampled),
            touching cell pairs. Tissue = not background, not exclude; glass = background (plain layer).
  analyse   asinh(raw / cf); per scope (all, groups, regions) x channel x level: GMM measures (separation.csv);
            exclusive / nested pairs with thresholds from the pooled cell-level GMM (pairs.csv); spill-in per
            marker (spillin.csv); mask quality (mask_quality.csv); optional check of the whole-cell mean against
            SPACEc feature CSVs (features_check.csv); figures.

Inputs (only read):
  --crops DIR          <unique_region>.tif or .ome.tif (page k = channel k)
  --cell-masks DIR     label masks <unique_region>_cells.npy / <unique_region>*.npy|.npz|.tif (0 = no cell)
  --channels FILE      channel names, one per line (channelnames.txt)
  --pixel-um / --ome-dir   full-resolution pixel size (or from the <unique_region>.json sidecars)
  --background DIR     <unique_region>.background.geojson (used where the annotations hold no background layer)
  --annotations DIR    annotations_geojson export (optional): exclude areas, cut classes, tears, ann_* compartments
  --classes CSV        qupath_classes.csv of the project (cut classes, area layers)
  --pairs CSV          analyse: columns type (exclusive | nested), a, b (nested: a inside b), channel names
  --groups CSV         analyse: columns region (regNNN), group, optional extra pooled scopes
  --features-check DIR analyse: <unique_region>*_features.csv (SPACEc) to compare the whole-cell mean with

Example:
  python tools/marker_separation.py extract --crops crops --cell-masks seg --channels channelnames.txt \\
      --pixel-um 0.5044 --background background --annotations annotations_geojson \\
      --classes projects/ITCAIM/qupath_classes.csv --out /mnt/d/weekend/separation/itcaim
  python tools/marker_separation.py analyse --out /mnt/d/weekend/separation/itcaim --pairs pairs.csv --groups groups.csv
"""
import argparse
import glob
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import separation as sep  # noqa: E402

LEVELS = ("pixel",) + sep.VARIANTS


# ------------------------------------------------------------------------------------------------ inputs

def read_channels(path):
    with open(path) as f:
        return [ln.strip() for ln in f if ln.strip()]


def find_crop(folder, region):
    for p in (os.path.join(folder, region + ".tif"), os.path.join(folder, region + ".ome.tif")):
        if os.path.isfile(p):
            return p
    return None


def region_of(path):
    b = os.path.basename(path)
    return b[:-len(".ome.tif")] if b.endswith(".ome.tif") else b[:-len(".tif")]


def load_labels(folder, region):
    import numpy as np
    for pat in (f"{region}_cells.npy", f"{region}*.npy", f"{region}*.npz", f"{region}*.tif", f"{region}*.tiff"):
        hits = sorted(glob.glob(os.path.join(glob.escape(folder), glob.escape(region) + pat[len(region):])))
        if hits:
            p = hits[0]
            if p.endswith(".npy"):
                return np.asarray(np.load(p)), p
            if p.endswith(".npz"):
                z = np.load(p)
                return np.asarray(z[z.files[0]]), p
            import tifffile
            return tifffile.imread(p), p
    return None, None


def channel_pages(tif, n_channels):
    s = tif.series[0]
    pages = list(s.pages) if len(s.pages) >= n_channels else list(tif.pages)
    if len(pages) < n_channels:
        raise ValueError(f"{tif.filename}: {len(pages)} pages, {n_channels} channel names")
    return pages[:n_channels]


def read_polygons(cfg):
    if not cfg.get("annotations"):
        return None, None, None
    from phenalizer import annotations as ann
    scheme = ann.read_class_scheme(cfg["classes"]) if cfg.get("classes") else ann.DEFAULT_SCHEME
    polygons, _, regions, _ = ann.read_annotations(cfg["annotations"], scheme=scheme)
    return polygons, regions, scheme


def region_areas(cfg, polygons, region, scheme):
    """(lumens, tears, exclude, background for the graph (minus drawn areas), plain background for pixels)."""
    import shapely
    from shapely.geometry import shape
    from phenalizer import hops
    cut = list(scheme.cut_classes) if scheme is not None else list(hops.DEFAULT_CUT_CLASSES)
    if ("background", "auto") not in cut:
        cut.append(("background", "auto"))
    lumens, bg_graph, tears, excl, bg_plain = [], [], [], [], []
    if polygons is not None and len(polygons):
        rp = polygons[polygons["unique_region"] == region]
        lumens, bg_graph = hops.region_cut_areas(polygons, region, cut)
        tears = list(rp.loc[(rp["layer"] == "integrity") & (rp["label"] == "tear"), "geometry"])
        excl = hops.exclude_geometries(polygons, region)
        bg_plain = [g for g in rp.loc[rp["layer"] == "background", "geometry"]
                    if g.geom_type in ("Polygon", "MultiPolygon")]
    if not bg_plain and cfg.get("background"):
        p = os.path.join(cfg["background"], region + ".background.geojson")
        if os.path.isfile(p):
            with open(p) as f:
                bg_plain = [shape(ft["geometry"]) for ft in json.load(f)["features"]]
            bg_graph = list(bg_plain)
            if polygons is not None and len(polygons):
                rp = polygons[polygons["unique_region"] == region]
                others = [g for g in rp["geometry"] if g.geom_type in ("Polygon", "MultiPolygon")]
                if others:
                    u = shapely.union_all(others)
                    bg_graph = [g.difference(u) for g in bg_graph]
    return lumens, tears, excl, [g for g in bg_graph if not g.is_empty], bg_plain


# ------------------------------------------------------------------------------------------------ extract

def extract(a):
    import numpy as np
    import tifffile
    from phenalizer import background as bg
    names = read_channels(a.channels)
    os.makedirs(os.path.join(a.out, "regions"), exist_ok=True)
    cfg = dict(crops=os.path.abspath(a.crops), cell_masks=os.path.abspath(a.cell_masks),
               channels=names, channels_file=os.path.abspath(a.channels), pixel_um=a.pixel_um,
               ome_dir=a.ome_dir and os.path.abspath(a.ome_dir), background=a.background and os.path.abspath(a.background),
               annotations=a.annotations and os.path.abspath(a.annotations),
               classes=a.classes and os.path.abspath(a.classes), ds=a.ds, n_pixels=a.n_pixels, n_glass=a.n_glass,
               cf=a.cf, mask_type=a.mask_type, name=a.name)
    with open(os.path.join(a.out, "config.json"), "w") as f:
        json.dump(cfg, f, indent=1)
    polygons, _, scheme = read_polygons(cfg)
    crops = sorted(glob.glob(os.path.join(glob.escape(a.crops), "*.tif")))
    regions = a.regions or sorted({region_of(p) for p in crops})
    for i, region in enumerate(regions):
        out = os.path.join(a.out, "regions", region + ".npz")
        if os.path.exists(out) and not a.overwrite:
            print(f"{region}: exists, skipped", flush=True)
            continue
        t0 = time.time()
        crop = find_crop(a.crops, region)
        lab, lpath = load_labels(a.cell_masks, region)
        if crop is None or lab is None:
            print(f"ERROR {region}: crop {crop}, mask {lpath}", flush=True)
            continue
        if a.ome_dir:
            with open(os.path.join(a.ome_dir, region + ".json")) as f:
                px = float(json.load(f)["pixel_size_um"][0])
        else:
            px = a.pixel_um
        _, _, excl, _, bg_plain = region_areas(cfg, polygons, region, scheme)
        if not bg_plain:
            print(f"ERROR {region}: no background layer / file", flush=True)
            continue
        geo = sep.CellGeometry(lab)
        touch = geo.touching(lab)
        shp = (lab.shape[0] // a.ds, lab.shape[1] // a.ds)
        del lab
        bgm = bg.rasterise(bg_plain, shp, a.ds)
        exm = bg.rasterise(excl, shp, a.ds) if excl else np.zeros(shp, bool)
        rng = np.random.default_rng(a.seed + i)
        tis = np.flatnonzero((~bgm & ~exm).ravel())
        gla = np.flatnonzero((bgm & ~exm).ravel())
        n_tissue_px = len(tis)
        tis = np.sort(rng.choice(tis, min(a.n_pixels, len(tis)), replace=False))
        gla = np.sort(rng.choice(gla, min(a.n_glass, len(gla)), replace=False))
        del bgm, exm
        feats = {v: np.full((geo.n, len(names)), np.nan, np.float32) for v in sep.VARIANTS}
        px_t = np.zeros((len(tis), len(names)), np.float32)
        px_g = np.zeros((len(gla), len(names)), np.float32)
        with tifffile.TiffFile(crop) as t:
            pages = channel_pages(t, len(names))
            for k, p in enumerate(pages):
                img = p.asarray()
                if img.shape != geo.shape:
                    raise ValueError(f"{region}: page {k} {img.shape} != mask {geo.shape}")
                for v, x in geo.features(img).items():
                    feats[v][:, k] = x
                d = bg.downsample_mean(img, a.ds).ravel()
                px_t[:, k] = d[tis]
                px_g[:, k] = d[gla]
                del img, d
        np.savez(out + ".part.npz", labels=geo.labels, x=geo.x, y=geo.y, area_px=geo.area_px,
                 max_depth=geo.max_depth, touching=touch, pixels_tissue=px_t, pixels_glass=px_g,
                 n_tissue_px=n_tissue_px, px_um=px, ds=a.ds,
                 **{f"npx_{v}": geo.n_px[v] for v in sep.VARIANTS}, **{f"raw_{v}": feats[v] for v in sep.VARIANTS})
        os.replace(out + ".part.npz", out)
        print(f"{region}: {geo.n} cells, {len(tis)} tissue / {len(gla)} glass px, mask {os.path.basename(lpath)} "
              f"({time.time() - t0:.0f} s)", flush=True)
        del geo, feats, px_t, px_g


# ------------------------------------------------------------------------------------------------ analyse

def load_regions(out, cf):
    import numpy as np
    import pandas as pd
    files = sorted(glob.glob(os.path.join(glob.escape(out), "regions", "*.npz")))
    obs, feats, raw_mean, px_t, px_g, touch, meta = [], {v: [] for v in sep.VARIANTS}, [], {}, {}, [], {}
    off = 0
    for f in files:
        region = os.path.basename(f)[:-4]
        z = np.load(f)
        n = len(z["labels"])
        obs.append(pd.DataFrame({"unique_region": region, "label": z["labels"], "x": z["x"], "y": z["y"],
                                 "area_px": z["area_px"], **{f"npx_{v}": z[f"npx_{v}"] for v in sep.VARIANTS}}))
        for v in sep.VARIANTS:
            feats[v].append(np.arcsinh(z[f"raw_{v}"] / cf).astype(np.float32))
        raw_mean.append(z["raw_mean"])
        px_t[region] = np.arcsinh(z["pixels_tissue"] / cf).astype(np.float32)
        px_g[region] = np.arcsinh(z["pixels_glass"] / cf).astype(np.float32)
        touch.append(z["touching"] + off)
        meta[region] = dict(px_um=float(z["px_um"]), ds=int(z["ds"]), n_tissue_px=int(z["n_tissue_px"]))
        off += n
    obs = pd.concat(obs, ignore_index=True)
    feats = {v: np.concatenate(x) for v, x in feats.items()}
    return obs, feats, np.concatenate(raw_mean), px_t, px_g, np.concatenate(touch), meta


def short(region):
    return region.rsplit("_", 1)[-1]


def load_annotated(out):
    """Regions of an extract folder plus the annotation columns: (cfg, names, name, mask_type, obs, feats, raw_mean,
    px_t, px_g, touch, meta, polygons, scheme, comp_cols, excluded, keep)."""
    import numpy as np
    from phenalizer import annotations as ann
    from phenalizer import hops
    with open(os.path.join(out, "config.json")) as f:
        cfg = json.load(f)
    names = cfg["channels"]
    name = cfg.get("name") or os.path.basename(os.path.normpath(out))
    mask_type = cfg.get("mask_type", "")
    t0 = time.time()
    obs, feats, raw_mean, px_t, px_g, touch, meta = load_regions(out, cfg["cf"])
    print(f"{name}: {len(meta)} regions, {len(obs)} cells, {len(names)} channels ({time.time() - t0:.0f} s)", flush=True)
    polygons, reg_table, scheme = read_polygons(cfg)
    comp_cols = []
    if polygons is not None:
        cols, _ = ann.assign_cells(obs[["unique_region", "x", "y"]], polygons, reg_table, scheme=scheme)
        for c in cols.columns:
            obs[c] = cols[c].to_numpy()
        comp_cols = [f"ann_{l}" for l in scheme.area_layers if f"ann_{l}" in obs and l not in hops.SUBORDINATE_LAYERS]
        excluded = obs["ann_exclude"].astype("boolean").fillna(False).to_numpy(bool)
    else:
        excluded = np.zeros(len(obs), bool)
    print(f"  excluded cells (exclude areas): {int(excluded.sum())}", flush=True)
    return (cfg, names, name, mask_type, obs, feats, raw_mean, px_t, px_g, touch, meta, polygons, scheme, comp_cols,
            excluded, ~excluded)


def build_graph(cfg, polygons, scheme, obs, keep, reg_arr, regions, touch):
    """Delaunay edges per region over the kept cells (cut rules of hops.py) and the touching pairs among them."""
    import numpy as np
    from phenalizer import hops
    t1 = time.time()
    gidx = np.flatnonzero(keep)
    edges = []
    for r in regions:
        ii = gidx[reg_arr[gidx] == r]
        if len(ii) < 3:
            continue
        lumens, tears, excl, bg_graph, _ = region_areas(cfg, polygons, r, scheme)
        e, _, reason = hops.region_graph(obs["x"].to_numpy()[ii] + 0.5, obs["y"].to_numpy()[ii] + 0.5, lumens, tears,
                                         excluded_areas=excl, background=bg_graph)
        edges.append(ii[e[reason == ""]])
    edges = np.concatenate(edges) if edges else np.zeros((0, 2), np.int64)
    tk = touch[keep[touch[:, 0]] & keep[touch[:, 1]]] if len(touch) else touch
    print(f"  graph: {len(edges)} kept Delaunay edges, {len(tk)} touching pairs ({time.time() - t1:.0f} s)", flush=True)
    return edges, tk


def analyse(a):
    import numpy as np
    import pandas as pd
    from scipy import stats
    from phenalizer import annotations as ann
    from phenalizer import hops
    cfg, names, name, mask_type, obs, feats, raw_mean, px_t, px_g, touch, meta, polygons, scheme, comp_cols, \
        excluded, keep = load_annotated(a.out)
    t0 = time.time()
    regions = list(meta)

    scopes = {"all": regions}
    if a.groups:
        g = pd.read_csv(a.groups, dtype=str)
        for grp, sub in g.groupby("group"):
            scopes[grp] = [r for r in regions if short(r) in set(sub["region"])]
    for r in regions:
        scopes[r] = [r]
    reg_arr = obs["unique_region"].to_numpy()

    # ---- separation measures (per scope; pooled scopes include shifts between regions)
    mpath = os.path.join(a.out, "separation.csv")
    if a.reuse_measures and os.path.isfile(mpath):
        S = pd.read_csv(mpath)
        print(f"  measures read from {mpath}", flush=True)
    else:
        rows = []
        t1 = time.time()
        for scope, rs in scopes.items():
            cm = np.isin(reg_arr, rs) & keep
            pt = np.concatenate([px_t[r] for r in rs])
            pg = np.concatenate([px_g[r] for r in rs])
            for k, ch in enumerate(names):
                base = dict(dataset=name, mask_type=mask_type, scope=scope,
                            scope_kind="region" if scope in meta else "pooled", marker=ch)
                m = sep.separation_measures(pt[:, k], pg[:, k])
                rows.append({**base, "level": "pixel", "variant": "pixel", **m})
                for v in sep.VARIANTS:
                    m = sep.separation_measures(feats[v][cm, k], pg[:, k])
                    rows.append({**base, "level": "cell", "variant": v, **m})
            print(f"  measures {scope}: {time.time() - t1:.0f} s", flush=True)
        S = pd.DataFrame(rows)
        pxd = S[S.variant == "pixel"][["scope", "marker", "ashman_d"]].rename(columns={"ashman_d": "d_pixel"})
        S = S.merge(pxd, on=["scope", "marker"], how="left")
        S["d_over_pixel"] = S["ashman_d"] / S["d_pixel"]
        S.to_csv(mpath, index=False)
    S["degenerate"] = S["degenerate"].astype(bool)

    # ---- per-region thresholds: the region is the unit (pooled fits mostly separate bright from dim regions)
    R = S[S.scope.isin(regions)]
    look = {(r.scope, r.marker, r.variant): r for r in R.itertuples()}
    codes = pd.Categorical(reg_arr, categories=regions).codes

    def per_cell(ch, v, field):
        return np.array([getattr(look[(r, ch, v)], field) for r in regions])[codes]

    def region_median(ch, v, field):
        x = [getattr(look[(r, ch, v)], field) for r in regions if not look[(r, ch, v)].degenerate]
        x = [y for y in x if np.isfinite(y)]
        return float(np.median(x)) if x else np.nan

    best = {}
    for ch in names:
        dm = {v: region_median(ch, v, "ashman_d") for v in sep.VARIANTS
              if sum(not look[(r, ch, v)].degenerate for r in regions) >= max(1, len(regions) / 2)}
        dm = {v: d for v, d in dm.items() if np.isfinite(d)}
        best[ch] = max(dm, key=dm.get) if dm else "mean"
    dmed = {(ch, v): region_median(ch, v, "ashman_d") for ch in names for v in LEVELS}
    vmed = {(ch, v): region_median(ch, v, "valley") for ch in names for v in LEVELS}

    def centred(ch, v):
        """Cell values minus the threshold of the cell's region, and False where that region's fit is degenerate."""
        k = names.index(ch)
        return feats[v][:, k] - per_cell(ch, v, "threshold"), ~per_cell(ch, v, "degenerate").astype(bool)

    # ---- factor-adjusted values: each marker minus its median curve over the common factor (median robust z of all
    # other channels) of its region; GMM per region on these residuals (pixel level and cells: mean and best variant)
    t1 = time.time()
    adj, arows = {}, []
    adj_vars = {ch: sorted({"mean", best[ch]}) for ch in names}
    for (ch, v) in [(c, v) for c in names for v in adj_vars[c]]:
        adj[(ch, v)] = np.full(len(obs), np.nan, np.float32)
    for r in regions:
        rm = (reg_arr == r) & keep
        Zp = sep.robust_z(px_t[r])
        Zc = sep.robust_z(feats["mean"][rm])
        gl = px_g[r]
        for k, ch in enumerate(names):
            base = dict(dataset=name, mask_type=mask_type, scope=r, marker=ch)
            res = sep.factor_residual(px_t[r][:, k], sep.common_factor(Zp, (k,)))
            arows.append({**base, "level": "pixel", "variant": "pixel", **sep.separation_measures(res)})
            cfc = sep.common_factor(Zc, (k,))
            for v in adj_vars[ch]:
                res = sep.factor_residual(feats[v][rm, k], cfc)
                adj[(ch, v)][rm] = res
                arows.append({**base, "level": "cell", "variant": v, **sep.separation_measures(res)})
        del Zp, Zc
    A = pd.DataFrame(arows)
    A["degenerate"] = A["degenerate"].astype(bool)
    A.to_csv(os.path.join(a.out, "separation_adjusted.csv"), index=False)
    alook = {(r.scope, r.marker, r.variant): r for r in A.itertuples()}
    print(f"  factor-adjusted measures: {time.time() - t1:.0f} s", flush=True)

    def centred_adj(ch, v):
        thr_r = np.array([alook[(r, ch, v)].threshold for r in regions])[codes]
        deg = np.array([bool(alook[(r, ch, v)].degenerate) for r in regions])[codes]
        x = adj[(ch, v)]
        return x - thr_r, ~deg & np.isfinite(x)

    def adj_median(ch, v, field="ashman_d"):
        x = [getattr(alook[(r, ch, v)], field) for r in regions if not alook[(r, ch, v)].degenerate]
        x = [y for y in x if np.isfinite(y)]
        return float(np.median(x)) if x else np.nan

    pooled = S[(S.scope == "all")].set_index(["marker", "variant"])["ashman_d"]
    pd.DataFrame({"marker": names, "best_variant": [best[c] for c in names],
                  "d_pixel_region_median": [dmed[(c, "pixel")] for c in names],
                  "d_mean_region_median": [dmed[(c, "mean")] for c in names],
                  "d_best_region_median": [dmed[(c, best[c])] for c in names],
                  "valley_pixel_region_median": [vmed[(c, "pixel")] for c in names],
                  "valley_mean_region_median": [vmed[(c, "mean")] for c in names],
                  "n_regions_mean_degenerate": [sum(look[(r, c, "mean")].degenerate for r in regions) for c in names],
                  "d_pixel_adj_region_median": [adj_median(c, "pixel") for c in names],
                  "d_mean_adj_region_median": [adj_median(c, "mean") for c in names],
                  "d_best_adj_region_median": [adj_median(c, best[c]) for c in names],
                  "w_pos_mean_adj_region_median": [adj_median(c, "mean", "w_pos") for c in names],
                  "d_pixel_pooled": [pooled.get((c, "pixel")) for c in names],
                  "d_mean_pooled": [pooled.get((c, "mean")) for c in names]}
                 ).to_csv(os.path.join(a.out, "best_variant.csv"), index=False)

    # ---- graph (Delaunay, cut rules of hops.py) per region over the kept cells
    edges, tk = build_graph(cfg, polygons, scheme, obs, keep, reg_arr, regions, touch)

    # ---- pairs
    pair_scopes = [("all", "", np.ones(len(obs), bool))]
    for grp, rs in scopes.items():
        if grp != "all" and grp not in meta:
            pair_scopes.append(("group", grp, np.isin(reg_arr, rs)))
    for c in comp_cols:
        for val in pd.unique(obs[c].dropna().astype(str)):
            m = (obs[c].astype(str) == val).to_numpy()
            if (m & keep).sum() >= a.min_cells:
                pair_scopes.append((c, val, m))
    prow = []
    P = pd.read_csv(a.pairs) if a.pairs else pd.DataFrame(columns=["type", "a", "b"])
    rng = np.random.default_rng(0)

    def rho(x, y, n_max=50_000):
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        if len(x) < 50:
            return np.nan
        if len(x) > n_max:
            i = rng.choice(len(x), n_max, replace=False)
            x, y = x[i], y[i]
        return float(stats.spearmanr(x, y)[0])

    dapi_k = names.index("DAPI") if "DAPI" in names else None

    def partial_by_region(matrix, pair, xy=None):
        """Median over regions of the partial Spearman of the pair given (a) the common factor (median robust z
        over all other channels, DAPI included) and (b) DAPI. ``matrix(r)``: (n, channels) of region r (the covariate
        source); ``xy(r)``: the two marker vectors (default: the pair's columns of the matrix)."""
        out = {k: [] for k in ("rho_partial_total", "rho_a_total", "rho_b_total", "rho_partial_dapi")}
        for r in regions:
            M = matrix(r)
            if len(M) < 50:
                continue
            x, y = xy(r) if xy else (M[:, pair[0]], M[:, pair[1]])
            cf = sep.common_factor(sep.robust_z(M), exclude=pair)
            _, pt, rxz, ryz = sep.partial_spearman(x, y, cf)
            out["rho_partial_total"].append(pt)
            out["rho_a_total"].append(rxz)
            out["rho_b_total"].append(ryz)
            if dapi_k is not None and dapi_k not in pair:
                out["rho_partial_dapi"].append(sep.partial_spearman(x, y, M[:, dapi_k])[1])
        return {k + "_region_median": float(np.nanmedian(v)) if len(v) else np.nan for k, v in out.items()}

    for _, p in P.iterrows():
        if p.a not in names or p.b not in names:
            print(f"  WARNING pair {p.a} / {p.b}: channel not in the panel", flush=True)
            continue
        ka, kb = names.index(p.a), names.index(p.b)
        rho_px = np.nanmedian([rho(px_t[r][:, ka], px_t[r][:, kb]) for r in regions])
        part_px = partial_by_region(lambda r: px_t[r], (ka, kb))
        for rule in ("mean", "best", "mean_adj", "best_adj"):
            va, vb = (("mean", "mean") if rule.startswith("mean") else (best[p.a], best[p.b]))
            is_adj = rule.endswith("_adj")
            ca, oka = (centred_adj if is_adj else centred)(p.a, va)
            cb, okb = (centred_adj if is_adj else centred)(p.b, vb)
            pa, pb = ca > 0, cb > 0
            for kind, val, m in pair_scopes:
                sel = m & keep & oka & okb
                if not sel.any():
                    continue
                ren = np.full(len(obs), -1)
                ren[sel] = np.arange(sel.sum())
                e = edges[sel[edges[:, 0]] & sel[edges[:, 1]]]
                s = sep.pair_stats(pa[sel], pb[sel], ren[e])
                s["rho_cell"] = rho(feats[va][sel, ka], feats[vb][sel, kb]) if len(np.unique(reg_arr[sel])) == 1 else \
                    rho(ca[sel], cb[sel])
                if is_adj:
                    s["rho_cell"] = rho(ca[sel], cb[sel])          # residuals: factor already removed
                if kind == "all" and not is_adj:
                    s["rho_cell_region_median"] = float(np.nanmedian(
                        [rho(feats[va][sel & (reg_arr == r), ka], feats[vb][sel & (reg_arr == r), kb]) for r in regions]))
                    s["rho_pixel_region_median"] = float(rho_px)
                    s.update({f"pixel_{k}": v for k, v in part_px.items()})
                    pc = partial_by_region(lambda r: feats["mean"][sel & (reg_arr == r)], (ka, kb),
                                           xy=lambda r: (feats[va][sel & (reg_arr == r), ka],
                                                         feats[vb][sel & (reg_arr == r), kb]))
                    s.update({f"cell_{k}": v for k, v in pc.items()})
                prow.append(dict(dataset=name, mask_type=mask_type, type=p.type, a=p.a, b=p.b, rule=rule,
                                 variant_a=va, variant_b=vb,
                                 d_a=adj_median(p.a, va) if is_adj else dmed[(p.a, va)],
                                 d_b=adj_median(p.b, vb) if is_adj else dmed[(p.b, vb)],
                                 valley_a=adj_median(p.a, va, "valley") if is_adj else vmed[(p.a, va)],
                                 valley_b=adj_median(p.b, vb, "valley") if is_adj else vmed[(p.b, vb)],
                                 n_regions=int(len(np.unique(reg_arr[sel]))),
                                 n_dropped_degenerate=int((m & keep & ~(oka & okb)).sum()),
                                 scope_kind=kind, scope=val, **s))
    pd.DataFrame(prow).to_csv(os.path.join(a.out, "pairs.csv"), index=False)

    # ---- spill-in per marker (values relative to the region threshold)
    srow = []
    for k, ch in enumerate(names):
        for rule in ("mean", "best", "mean_adj", "best_adj"):
            v = "mean" if rule.startswith("mean") else best[ch]
            c, ok = (centred_adj if rule.endswith("_adj") else centred)(ch, v)
            for kind, val, m in pair_scopes:
                sel = m & keep & ok
                if not sel.any():
                    continue
                ren = np.full(len(obs), -1)
                ren[sel] = np.arange(sel.sum())
                e = tk[sel[tk[:, 0]] & sel[tk[:, 1]]] if len(tk) else tk
                s = sep.spill_in(c[sel], c[sel] > 0, ren[e], feats["ring"][sel, k], feats["core"][sel, k])
                srow.append(dict(dataset=name, mask_type=mask_type, marker=ch, rule=rule, variant=v,
                                 d=adj_median(ch, v) if rule.endswith("_adj") else dmed[(ch, v)],
                                 scope_kind=kind, scope=val, **s))
    pd.DataFrame(srow).to_csv(os.path.join(a.out, "spillin.csv"), index=False)

    # ---- mask quality
    qrow = []
    dapi = names.index("DAPI") if "DAPI" in names else 0
    for scope, rs in scopes.items():
        cm = np.isin(reg_arr, rs) & keep
        px = np.mean([meta[r]["px_um"] for r in rs])
        if scope in meta:
            dthr = float(S[(S.scope == scope) & (S.variant == "pixel") & (S.marker == names[dapi])]["threshold"].iloc[0])
            dt = np.full(cm.sum(), dthr)
        else:
            dmap = {r: float(S[(S.scope == r) & (S.variant == "pixel") & (S.marker == names[dapi])]["threshold"].iloc[0])
                    for r in rs}
            dt = np.array([dmap[r] for r in reg_arr[cm]])
        q = sep.mask_quality(obs["area_px"].to_numpy()[cm], px, feats["p90"][cm, dapi], dt)
        tissue_mm2 = sum(meta[r]["n_tissue_px"] * (meta[r]["ds"] * meta[r]["px_um"]) ** 2 for r in rs) / 1e6
        qrow.append(dict(dataset=name, mask_type=mask_type, scope=scope, **q, tissue_mm2=tissue_mm2,
                         cells_per_mm2=q["n_cells"] / tissue_mm2 if tissue_mm2 else np.nan,
                         share_erode2_empty=float((obs["npx_erode2"].to_numpy()[cm] == 0).mean()),
                         n_excluded=int((np.isin(reg_arr, rs) & excluded).sum())))
    pd.DataFrame(qrow).to_csv(os.path.join(a.out, "mask_quality.csv"), index=False)

    # ---- whole-cell mean vs SPACEc features
    if a.features_check:
        crow = []
        for r in regions:
            hits = sorted(glob.glob(os.path.join(glob.escape(a.features_check), glob.escape(r) + "*_features.csv")))
            if not hits:
                continue
            fdf = pd.read_csv(hits[0])
            m = (reg_arr == r)
            mine = pd.DataFrame(raw_mean[m], columns=names)
            mine["label"] = obs["label"].to_numpy()[m]
            j = mine.merge(fdf, on="label", suffixes=("", "_spacec"))
            for ch in names:
                if ch not in fdf:
                    continue
                d = np.abs(j[ch].to_numpy(float) - j[ch + "_spacec"].to_numpy(float))
                rel = d / np.maximum(np.abs(j[ch + "_spacec"].to_numpy(float)), 1e-9)
                crow.append(dict(unique_region=r, marker=ch, n_matched=len(j), n_mask_only=int(m.sum() - len(j)),
                                 n_csv_only=int(len(fdf) - len(j)), max_abs_diff=float(d.max()),
                                 max_rel_diff=float(rel.max()), area_max_abs_diff=float(np.abs(
                                     j["area"].to_numpy(float) - obs.loc[m, "area_px"].to_numpy(float)[
                                         np.searchsorted(mine["label"].to_numpy(), j["label"].to_numpy())]).max())))
        C = pd.DataFrame(crow)
        C.to_csv(os.path.join(a.out, "features_check.csv"), index=False)
        if len(C):
            print(f"  SPACEc check: {C.n_matched.iloc[0]} cells matched, max abs diff {C.max_abs_diff.max():.4g}, "
                  f"max rel diff {C.max_rel_diff.max():.3g}", flush=True)

    # ---- figures
    if not a.no_figures:
        figures(a.out, name, mask_type, names, S, feats, px_t, px_g, obs, keep, reg_arr, scopes, meta, best, centred,
                edges, P, dmed)
    print(f"{name}: done ({time.time() - t0:.0f} s)", flush=True)


# ------------------------------------------------------------------------------------------------ figures

VAR_COLORS = {"mean": "#003754", "erode1": "#009AA9", "erode2": "#7876B6", "core": "#AF1821", "ring": "#9D7220",
              "median": "#EA5451", "p90": "#2ca02c"}


def figures(out, name, mask_type, names, S, feats, px_t, px_g, obs, keep, reg_arr, scopes, meta, best, centred, edges, P,
            dmed):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fd = os.path.join(out, "figures")
    os.makedirs(os.path.join(fd, "markers"), exist_ok=True)
    os.makedirs(os.path.join(fd, "pairs"), exist_ok=True)
    panel_scopes = [s for s in scopes if s not in meta]          # all + groups
    for k, ch in enumerate(names):
        fig, axes = plt.subplots(1, len(panel_scopes) + 1, figsize=(5.5 * (len(panel_scopes) + 1), 4.6), squeeze=False)
        ax = axes[0, -1]
        rthr = S[(S.marker == ch) & S.scope.isin(list(meta))].set_index(["scope", "variant"])
        pt = np.concatenate([px_t[r][:, k] - rthr.loc[(r, "pixel"), "threshold"] for r in meta
                             if not rthr.loc[(r, "pixel"), "degenerate"]] or [np.zeros(0)])
        curves = [(pt, "tissue px", dict(color="k", lw=2))]
        for v in sep.VARIANTS:
            c, ok = centred(ch, v)
            curves.append((c[ok & keep], f"cell {v}", dict(color=VAR_COLORS[v], lw=1)))
        allv = np.concatenate([c for c, *_ in curves])
        allv = allv[np.isfinite(allv)]
        if len(allv):
            bins = np.linspace(*np.quantile(allv, [0.001, 0.999]), 150)
            for vals, lab, kw in curves:
                vals = vals[np.isfinite(vals)]
                if len(vals):
                    h, e = np.histogram(vals, bins=bins, density=True)
                    ax.plot(0.5 * (e[1:] + e[:-1]), h, label=f"{lab} D~{dmed[(ch, lab.split()[-1] if lab != 'tissue px' else 'pixel')]:.2f}", **kw)
            ax.axvline(0, color="k", ls=":", lw=1)
            ax.set_yscale("log")
            ax.set_ylim(bottom=1e-3)
            ax.legend(fontsize=6.5)
        ax.set_xlabel("asinh - GMM threshold of the region (per level)")
        ax.set_title("all regions, each centred on its own threshold (D~ = median over regions)", fontsize=9)
        for ax, scope in zip(axes[0], panel_scopes):
            rs = scopes[scope]
            cm = np.isin(reg_arr, rs) & keep
            pt = np.concatenate([px_t[r][:, k] for r in rs])
            pg = np.concatenate([px_g[r][:, k] for r in rs])
            lo, hi = np.nanquantile(np.concatenate([pt, pg]), [0.001, 0.999])
            hi = max(hi, np.nanquantile(feats["p90"][cm, k], 0.999))
            bins = np.linspace(lo, hi, 150)
            sub = S[(S.scope == scope) & (S.marker == ch)].set_index("variant")
            for vals, lab, kw in ((pg, "glass px", dict(color="0.6", ls="--")),
                                  (pt, f"tissue px D={sub.loc['pixel', 'ashman_d']:.2f}", dict(color="k", lw=2))):
                h, e = np.histogram(vals[np.isfinite(vals)], bins=bins, density=True)
                ax.plot(0.5 * (e[1:] + e[:-1]), h, label=lab, **kw)
            for v in ("mean", "erode1", "erode2", "core", "ring", "median", "p90"):
                x = feats[v][cm, k]
                h, e = np.histogram(x[np.isfinite(x)], bins=bins, density=True)
                ax.plot(0.5 * (e[1:] + e[:-1]), h, color=VAR_COLORS[v], lw=1,
                        label=f"cell {v} D={sub.loc[v, 'ashman_d']:.2f}" + (" *" if v == best[ch] else ""))
            ax.axvline(sub.loc["pixel", "threshold"], color="k", ls=":", lw=1)
            ax.axvline(sub.loc["mean", "threshold"], color=VAR_COLORS["mean"], ls=":", lw=1)
            ax.set_yscale("log")
            ax.set_ylim(bottom=1e-3)
            ax.set_xlabel(f"asinh({ch} / cf)")
            ax.set_title(f"{scope} ({cm.sum()} cells), pooled: includes shifts between regions", fontsize=9)
            ax.legend(fontsize=6.5)
        fig.suptitle(f"{name}: {ch}; tissue pixels (no segmentation) vs cell variants ({mask_type} masks)\n"
                     "dotted: GMM thresholds (pixel, cell mean); * best cell variant (highest D)", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(fd, "markers", f"{safe(ch)}.png"), dpi=110)
        plt.close(fig)

    # overview: Ashman D per marker x level (pooled) and pixel D per region
    for scope in panel_scopes:
        sub = S[S.scope == scope].pivot_table(index="marker", columns="variant", values="ashman_d").reindex(names)[list(LEVELS)]
        fig, ax = plt.subplots(figsize=(7, 0.28 * len(names) + 1.5))
        im = ax.imshow(sub.to_numpy(), aspect="auto", cmap="viridis", vmin=0, vmax=4)
        deg = S[S.scope == scope].assign(degenerate=lambda d: d.degenerate.astype(float)).pivot_table(
            index="marker", columns="variant", values="degenerate").reindex(names)[list(LEVELS)].to_numpy()
        for (i, j), v in np.ndenumerate(sub.to_numpy()):
            if np.isfinite(v):
                ax.text(j, i, f"{v:.1f}" + ("!" if deg[i, j] > 0 else ""), ha="center", va="center", fontsize=6,
                        color="w" if v < 2.5 else "k")
        ax.set_xticks(range(len(LEVELS)), LEVELS, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(names)), names, fontsize=7)
        ax.set_title(f"{name} ({scope}): Ashman's D, pixel vs cell variants ({mask_type} masks)\n"
                     "! = degenerate fit (a component < 1 % or sd < 0.01): D not meaningful", fontsize=9)
        fig.colorbar(im, ax=ax, label="Ashman's D (> 2: clean)")
        fig.tight_layout()
        fig.savefig(os.path.join(fd, f"overview_D_{safe(scope)}.png"), dpi=130)
        plt.close(fig)
    rs = [r for r in scopes if r in meta]
    for level in ("pixel", "mean"):
        sub = S[(S.variant == level) & S.scope.isin(rs)].pivot_table(index="marker", columns="scope", values="ashman_d"
                                                                     ).reindex(index=names, columns=rs)
        fig, ax = plt.subplots(figsize=(0.35 * len(rs) + 3, 0.28 * len(names) + 1.8))
        im = ax.imshow(sub.to_numpy(), aspect="auto", cmap="viridis", vmin=0, vmax=4)
        ax.set_xticks(range(len(rs)), [short(r) for r in rs], rotation=90, fontsize=7)
        ax.set_yticks(range(len(names)), names, fontsize=7)
        ax.set_title(f"{name}: Ashman's D per region, {level}" + ("" if level == "pixel" else f" ({mask_type} masks)"),
                     fontsize=9)
        fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(os.path.join(fd, f"D_by_region_{level}.png"), dpi=130)
        plt.close(fig)

    # pairs: hexbins, contact vs no contact
    rng = np.random.default_rng(0)
    for _, p in P.iterrows():
        if p.a not in names or p.b not in names:
            continue
        ka, kb = names.index(p.a), names.index(p.b)
        fig, axes = plt.subplots(2, 2, figsize=(9, 8.5))
        for row, rule in enumerate(("mean", "best")):
            va, vb = ("mean", "mean") if rule == "mean" else (best[p.a], best[p.b])
            xa, oka = centred(p.a, va)
            xb, okb = centred(p.b, vb)
            pa, pb = xa > 0, xb > 0
            contact = sep.touches(edges, pa & ~pb, len(xa)) | sep.touches(edges, pb & ~pa, len(xa))
            ok = keep & oka & okb & np.isfinite(xa) & np.isfinite(xb)
            if ok.sum() < 10:
                for ax in axes[row]:
                    ax.set_title(f"{rule}: degenerate fit in every region", fontsize=9)
                continue
            ext = tuple(np.quantile(xa[ok], [0.001, 0.999])) + tuple(np.quantile(xb[ok], [0.001, 0.999]))
            for col, (lab, m) in enumerate((("contact", ok & contact), ("no contact", ok & ~contact))):
                ax = axes[row, col]
                ii = np.flatnonzero(m)
                if len(ii) > 300_000:
                    ii = rng.choice(ii, 300_000, replace=False)
                dp = (pa & pb)[m].mean() if m.any() else np.nan
                if len(ii):
                    ax.hexbin(xa[ii], xb[ii], gridsize=70, bins="log", extent=ext, cmap="viridis", mincnt=1)
                ax.axvline(0, color="#EA5451", lw=1)
                ax.axhline(0, color="#EA5451", lw=1)
                ax.set_xlabel(f"{p.a} ({va}, D {dmed[(p.a, va)]:.1f}) - region threshold")
                ax.set_ylabel(f"{p.b} ({vb}, D {dmed[(p.b, vb)]:.1f}) - region threshold")
                ax.set_title(f"{rule}: {lab} (n={m.sum()}, DP {100 * dp:.2f} %)", fontsize=9)
        fig.suptitle(f"{name}: {p.type} pair {p.a} / {p.b} ({mask_type} masks); asinh minus the GMM threshold of each\n"
                     "cell's region (D = median over regions); contact = Delaunay neighbour single-positive for either marker",
                     fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(fd, "pairs", f"{p.type}_{safe(p.a)}__{safe(p.b)}.png"), dpi=110)
        plt.close(fig)


def safe(s):
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(s))


# ------------------------------------------------------------------------------------------------ factors

def read_lineages(path):
    import pandas as pd
    t = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {r.channel: {x.strip() for x in r.lineages.split(";") if x.strip()} for r in t.itertuples()}


def factors(a):
    """Pairs under several common-factor definitions, each built per pair (both markers of the pair left out):
    none (raw values), median (median robust z of the other channels), floor (their 25th percentile), lineage
    (median over the channels outside both markers' lineages), dapi (DAPI alone). Per region: residuals of both
    markers (median curve over the factor), GMM per marker on them, partial Spearman at pixel and cell level,
    pixel-level double positives; pooled: pair statistics with the per-region thresholds."""
    import numpy as np
    import pandas as pd
    cfg, names, name, mask_type, obs, feats, raw_mean, px_t, px_g, touch, meta, polygons, scheme, comp_cols, \
        excluded, keep = load_annotated(a.out)
    del raw_mean
    t0 = time.time()
    regions = list(meta)
    reg_arr = obs["unique_region"].to_numpy()
    lin = read_lineages(a.lineages) if a.lineages else None
    if lin is not None:
        missing = [c for c in names if c not in lin]
        if missing:
            print(f"  WARNING channels without a row in the lineage table (no tags): {missing}", flush=True)
    dapi_k = names.index("DAPI") if "DAPI" in names else None
    kinds = ["none", "median", "floor"] + (["lineage"] if lin is not None else []) + (["dapi"] if dapi_k is not None else [])
    P = pd.read_csv(a.pairs)
    P = P[P.a.isin(names) & P.b.isin(names)].reset_index(drop=True)
    edges, _ = build_graph(cfg, polygons, scheme, obs, keep, reg_arr, regions, touch)

    def excl(kind, ka, kb):
        if kind == "lineage":
            return sep.lineage_exclude(names, lin, (names[ka], names[kb]))
        return (ka, kb)

    def factor(Z, M, kind, ka, kb):
        if kind == "dapi":
            return M[:, dapi_k].astype(np.float64)
        ex = excl(kind, ka, kb)
        if len(ex) >= Z.shape[1]:
            return None
        return sep.common_factor(Z, ex, q=0.25 if kind == "floor" else 0.5)

    n = len(obs)
    pos = {(i, k): (np.zeros(n, bool), np.zeros(n, bool), np.zeros(n, bool)) for i in range(len(P)) for k in kinds}
    rows = []
    for r in regions:
        t1 = time.time()
        rm = np.flatnonzero((reg_arr == r) & keep)
        if len(rm) < 50:
            continue
        Mp, Mc = px_t[r], feats["mean"][rm]
        Zp, Zc = sep.robust_z(Mp), sep.robust_z(Mc)
        for i, p in P.iterrows():
            ka, kb = names.index(p.a), names.index(p.b)
            for kind in kinds:
                base = dict(dataset=name, mask_type=mask_type, type=p.type, a=p.a, b=p.b, factor=kind, region=r)
                if kind == "none":
                    fp = fc = None
                else:
                    fp, fc = factor(Zp, Mp, kind, ka, kb), factor(Zc, Mc, kind, ka, kb)
                    if fp is None:
                        rows.append({**base, "n_factor_channels": 0})
                        continue
                nf = {"none": 0, "dapi": 1}.get(kind, Zp.shape[1] - len(excl(kind, ka, kb)))
                row = {**base, "n_factor_channels": nf, "n_cells": len(rm)}
                # pixel level
                xa, xb = Mp[:, ka].astype(np.float64), Mp[:, kb].astype(np.float64)
                if fp is not None:
                    xa, xb = sep.factor_residual(xa, fp), sep.factor_residual(xb, fp)
                    _, row["pixel_rho_partial"], row["pixel_rho_a_factor"], row["pixel_rho_b_factor"] = \
                        sep.partial_spearman(Mp[:, ka], Mp[:, kb], fp)
                ma, mb = sep.separation_measures(xa), sep.separation_measures(xb)
                row.update(pixel_d_a=ma["ashman_d"], pixel_d_b=mb["ashman_d"], pixel_w_pos_a=ma["w_pos"],
                           pixel_w_pos_b=mb["w_pos"], pixel_degenerate=bool(ma["degenerate"] or mb["degenerate"]))
                if not row["pixel_degenerate"]:
                    pa, pb = xa > ma["threshold"], xb > mb["threshold"]
                    row.update(pixel_share_a=pa.mean(), pixel_share_b=pb.mean(), pixel_dp=(pa & pb).mean(),
                               pixel_dp_obs_exp=(pa & pb).mean() / max(pa.mean() * pb.mean(), 1e-12))
                # cell level (whole-cell mean)
                ca, cb = Mc[:, ka].astype(np.float64), Mc[:, kb].astype(np.float64)
                if fc is not None:
                    ca, cb = sep.factor_residual(ca, fc), sep.factor_residual(cb, fc)
                    _, row["cell_rho_partial"], row["cell_rho_a_factor"], row["cell_rho_b_factor"] = \
                        sep.partial_spearman(Mc[:, ka], Mc[:, kb], fc)
                    if dapi_k is not None and kind != "dapi":
                        row["cell_rho_factor_dapi"] = sep.partial_spearman(fc, Mc[:, dapi_k], fc)[0]
                ma, mb = sep.separation_measures(ca), sep.separation_measures(cb)
                row.update(cell_d_a=ma["ashman_d"], cell_d_b=mb["ashman_d"], cell_w_pos_a=ma["w_pos"],
                           cell_w_pos_b=mb["w_pos"], cell_degenerate=bool(ma["degenerate"] or mb["degenerate"]))
                if not row["cell_degenerate"]:
                    A, B, OK = pos[(i, kind)]
                    A[rm], B[rm], OK[rm] = ca > ma["threshold"], cb > mb["threshold"], np.isfinite(ca) & np.isfinite(cb)
                rows.append(row)
        del Zp, Zc
        print(f"  {short(r)}: {time.time() - t1:.0f} s", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(a.out, "factors_regions.csv"), index=False)

    scopes = [("all", np.ones(n, bool))]
    if a.groups:
        g = pd.read_csv(a.groups, dtype=str)
        for grp, sub in g.groupby("group"):
            scopes.append((grp, np.isin(reg_arr, [r for r in regions if short(r) in set(sub["region"])])))
    out = []
    for i, p in P.iterrows():
        for kind in kinds:
            A, B, OK = pos[(i, kind)]
            rr = R[(R.a == p.a) & (R.b == p.b) & (R.factor == kind)]
            for scope, m in scopes:
                sel = m & keep & OK
                if sel.sum() < a.min_cells:
                    continue
                ren = np.full(n, -1)
                ren[sel] = np.arange(sel.sum())
                e = edges[sel[edges[:, 0]] & sel[edges[:, 1]]]
                st = sep.pair_stats(A[sel], B[sel], ren[e])
                rs = rr[rr.region.isin(np.unique(reg_arr[sel]))]
                med = {f"{c}_region_median": float(np.nanmedian(rs[c])) if c in rs and rs[c].notna().any() else np.nan
                       for c in ("n_factor_channels", "pixel_d_a", "pixel_d_b", "cell_d_a", "cell_d_b", "cell_w_pos_a",
                                 "cell_w_pos_b", "pixel_rho_partial", "cell_rho_partial", "pixel_dp_obs_exp",
                                 "cell_rho_a_factor", "cell_rho_b_factor", "cell_rho_factor_dapi")}
                out.append(dict(dataset=name, mask_type=mask_type, type=p.type, a=p.a, b=p.b, factor=kind, scope=scope,
                                n_regions=int(len(rs)), **med, **st))
    F = pd.DataFrame(out)
    F.to_csv(os.path.join(a.out, "factors_pairs.csv"), index=False)
    if not a.no_figures:
        factor_figure(a.out, name, mask_type, F, kinds)
    print(f"{name}: factors done ({time.time() - t0:.0f} s)", flush=True)


FACTOR_COLORS = {"none": "#7f7f7f", "median": "#003754", "floor": "#009AA9", "lineage": "#9D7220", "dapi": "#7876B6"}


def factor_figure(out, name, mask_type, F, kinds):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    F = F[F.scope == "all"]
    labels = [f"{r.a} / {r.b}" for r in F[F.factor == kinds[0]].itertuples()]
    types = [r.type for r in F[F.factor == kinds[0]].itertuples()]
    fig, axes = plt.subplots(1, 3, figsize=(15, 0.32 * len(labels) + 2), sharey=True)
    y = np.arange(len(labels))
    for ax, col, title, ref in zip(axes, ("dp_obs_over_exp", "pixel_rho_partial_region_median", "cell_d_a_region_median"),
                                   ("cells: double positives, observed / expected", "pixels: partial Spearman (median over regions)",
                                    "cells: D of marker a (median over regions)"), (1, 0, 2)):
        for j, k in enumerate(kinds):
            sub = F[F.factor == k].set_index(["a", "b"])
            v = [sub.loc[(l.split(" / ")[0], l.split(" / ")[1]), col] if col in sub else np.nan for l in labels]
            ax.scatter(v, y + (j - len(kinds) / 2) * 0.12, s=18, color=FACTOR_COLORS[k], label=k)
        ax.axvline(ref, color="k", lw=0.7, ls=":")
        ax.set_title(title, fontsize=9)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([f"{l}  ({t[0]})" for l, t in zip(labels, types)], fontsize=8)
    axes[0].invert_yaxis()
    axes[0].set_xscale("log")
    axes[0].legend(fontsize=8, title="factor", loc="lower right")
    fig.suptitle(f"{name} ({mask_type}): pairs under each common-factor definition (e = exclusive, n = nested)", fontsize=10)
    fig.tight_layout()
    os.makedirs(os.path.join(out, "figures"), exist_ok=True)
    fig.savefig(os.path.join(out, "figures", "factors_pairs.png"), dpi=120)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--crops", required=True)
    e.add_argument("--cell-masks", required=True)
    e.add_argument("--channels", required=True)
    g = e.add_mutually_exclusive_group(required=True)
    g.add_argument("--pixel-um", type=float)
    g.add_argument("--ome-dir")
    e.add_argument("--background")
    e.add_argument("--annotations")
    e.add_argument("--classes")
    e.add_argument("--out", required=True)
    e.add_argument("--name")
    e.add_argument("--mask-type", required=True, help="e.g. rough-DAPI, Mesmer (goes into every output row)")
    e.add_argument("--regions", nargs="*")
    e.add_argument("--ds", type=int, default=2)
    e.add_argument("--n-pixels", type=int, default=150_000, help="tissue pixels sampled per region")
    e.add_argument("--n-glass", type=int, default=50_000, help="glass pixels sampled per region")
    e.add_argument("--cf", type=float, default=sep.CF)
    e.add_argument("--seed", type=int, default=0)
    e.add_argument("--overwrite", action="store_true")
    n = sub.add_parser("analyse")
    n.add_argument("--out", required=True)
    n.add_argument("--pairs")
    n.add_argument("--groups")
    n.add_argument("--features-check")
    n.add_argument("--min-cells", type=int, default=200, help="smallest compartment for pairs / spill-in")
    n.add_argument("--no-figures", action="store_true")
    n.add_argument("--reuse-measures", action="store_true", help="read separation.csv instead of fitting again")
    f = sub.add_parser("factors", help="pairs under several common-factor definitions (after extract)")
    f.add_argument("--out", required=True)
    f.add_argument("--pairs", required=True)
    f.add_argument("--lineages", help="CSV channel,lineages (tags separated by ';'): enables the lineage factor")
    f.add_argument("--groups")
    f.add_argument("--min-cells", type=int, default=200)
    f.add_argument("--no-figures", action="store_true")
    a = ap.parse_args(argv)
    {"extract": extract, "analyse": analyse, "factors": factors}[a.cmd](a)


if __name__ == "__main__":
    main()
