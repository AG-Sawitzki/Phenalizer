#!/usr/bin/env python3
"""Hop distances to target cells on a Delaunay graph whose edges do not cross drawn lumens.

Input: an h5ad (best: the output of tools/import_annotations.py, so ``ann_integrity_piece`` exists for the
within-piece Euclidean distance) and the GeoJSON folder with the lumens (and tears). The input is only read.

Targets (at least one target or --types):
    --lining-px N                  cells within N px of a lumen edge -> hops_to_lining
                                   (--lining-class LAYER:LABEL: only these classes' edges; default: all cut classes)
    --marker NAME --threshold T    asinh level of NAME > T -> hops_to_<NAME>_pos
    --marker NAME --quantile Q     same, threshold = Q-quantile of NAME over the cells of the file
Cell types:
    --types COL [--n-perm N]       hops from every cell of type A to the nearest cell of type B, all pairs,
                                   per region -> <out stem>_type_pairs.csv + heatmap per region; with
                                   --n-perm: labels shuffled within the region N times (graph fixed)
Marker levels come from layers["asinh"]; older files without it need --features-dir (folder with
<unique_region>_features.csv) and --cf (asinh cofactor, settings asinh.cf).

Output (--out, never the input):
    <out>.h5ad                       copy with hops_to_<target> (int, -1 = unreachable, -2 = excluded) and
                                     dist_to_<target>_px (Euclidean within the same piece, NaN across pieces)
    <out stem>_hop_edges.csv         every Delaunay edge: region, i, j, cells, length, cut, reason
    <out stem>_hop_regions.csv       per region: edges, cuts per reason, targets, unreachable cells
    <out stem>_hops_qc/<region>_<target>.png   graph with cut edges red, cells coloured by hops

Example (reg011):
    python tools/compute_hops.py --h5ad reg011_annotated.h5ad --annotations annotations_v2 \\
        --lining-px 15 --marker MUC1 --quantile 0.9 --features-dir test_run_reg011 --cf 150 \\
        --images ome --out hops/reg011_hops.h5ad
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import annotations as ann  # noqa: E402
from phenalizer import hops  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, help="input h5ad (only read)")
    ap.add_argument("--annotations", required=True, help="folder with <unique_region>.geojson")
    ap.add_argument("--out", required=True, help="output h5ad (copy)")
    ap.add_argument("--lining-px", type=float, help="target: cells within this distance of a lumen edge")
    ap.add_argument("--marker", help="target: marker-positive cells (asinh level)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--threshold", type=float, help="asinh threshold for --marker")
    g.add_argument("--quantile", type=float, help="threshold = this quantile of --marker over all cells")
    ap.add_argument("--features-dir", help="old files without layers['asinh']: folder with <region>_features.csv")
    ap.add_argument("--cf", type=float, help="asinh cofactor for --features-dir (settings asinh.cf)")
    ap.add_argument("--types", help="obs column with cell types: type-pair hop table")
    ap.add_argument("--n-perm", type=int, default=0, help="label shuffles per region for --types (default 0)")
    ap.add_argument("--min-type-cells", type=int, default=1, help="types with fewer cells in a region are skipped")
    ap.add_argument("--classes", help="projects/<name>/qupath_classes.csv: classes with cut_graph=yes are not crossed "
                                      "(default: architecture:lumen)")
    ap.add_argument("--cut-class", action="append", default=[], metavar="LAYER:LABEL",
                    help="class the graph must not cross (repeatable; overrides --classes)")
    ap.add_argument("--lining-class", action="append", default=[], metavar="LAYER:LABEL",
                    help="class whose edge defines --lining-px (repeatable; default: the cut classes), e.g. "
                         "cut at alveolar air spaces but measure to the airway and vessel lining only")
    ap.add_argument("--keep-excluded", action="store_true",
                    help="keep cells in exclude areas as ordinary cells (default: dropped; the areas cut the graph)")
    ap.add_argument("--cut-tears", action="store_true", help="also cut edges that cross a tear line (default: kept)")
    ap.add_argument("--max-edge-px", type=float, help="also cut edges longer than this (default: off)")
    ap.add_argument("--images", help="folder with <unique_region>.ome.tif: DAPI behind the QC figures")
    ap.add_argument("--no-qc", action="store_true")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)

    import anndata as ad
    import numpy as np
    import pandas as pd

    if os.path.abspath(a.out) == os.path.abspath(a.h5ad):
        sys.exit("ERROR: --out is the input file; the input is never overwritten")
    if os.path.exists(a.out) and not a.overwrite:
        sys.exit(f"ERROR: {a.out} exists (use --overwrite)")
    if a.lining_px is None and a.marker is None and a.types is None:
        sys.exit("ERROR: give at least one target (--lining-px, --marker) or --types")
    if a.marker and a.threshold is None and a.quantile is None:
        sys.exit("ERROR: --marker needs --threshold or --quantile")

    scheme = ann.read_class_scheme(a.classes) if a.classes else None
    if a.cut_class:
        cut_classes = [tuple(c.split(":", 1)) for c in a.cut_class]
    elif scheme is not None:
        cut_classes = scheme.cut_classes
    else:
        cut_classes = list(hops.DEFAULT_CUT_CLASSES)
    if not cut_classes:
        print("WARNING: no cut classes: the graph is cut nowhere (only --cut-tears / --max-edge-px)")
    print("cut classes:", ", ".join(f"{l}:{b}" for l, b in cut_classes) or "none")
    adata = ad.read_h5ad(a.h5ad)
    polygons, issues, _, _ = ann.read_annotations(a.annotations, scheme=scheme)
    obs = adata.obs
    X = obs["x"].to_numpy(float) + hops.PIXEL_CENTER
    Y = obs["y"].to_numpy(float) + hops.PIXEL_CENTER
    reg = obs["unique_region"].astype(str).to_numpy()

    targets, info = {}, {}
    if a.lining_px is not None:
        lining_classes = [tuple(c.split(":", 1)) for c in a.lining_class] or cut_classes
        lin = np.zeros(len(obs), bool)
        for r in pd.unique(reg):
            m = reg == r
            lin[m] = hops.lining_cells(X[m], Y[m], hops.cut_geometries(polygons, r, lining_classes), a.lining_px)
        targets["lining"] = lin
        info["lining"] = (f"centroid within {a.lining_px:g} px of the edge of a cut area" if not a.lining_class else
                          f"centroid within {a.lining_px:g} px of the edge of " + ", ".join(a.lining_class))
    if a.marker:
        if "asinh" not in adata.layers:
            if not (a.features_dir and a.cf):
                sys.exit("ERROR: no layers['asinh'] in the file: give --features-dir and --cf")
            from phenalizer.preprocessing import asinh_layer_from_features
            asinh_layer_from_features(adata, a.features_dir, a.cf)
        var = a.marker.replace(" ", ".")
        if var not in adata.var_names:
            sys.exit(f"ERROR: marker {a.marker!r} not in var_names")
        v = np.asarray(adata[:, var].layers["asinh"]).ravel().astype(float)
        thr = a.threshold if a.threshold is not None else float(np.quantile(v, a.quantile))
        name = f"{var}_pos"
        targets[name] = hops.marker_positive(v, thr)
        info[name] = f"asinh {a.marker} > {thr:.4g}" + (f" (quantile {a.quantile:g})" if a.quantile is not None else "")

    if a.types and a.types not in obs:
        sys.exit(f"ERROR: obs has no column {a.types!r}")
    drop = not a.keep_excluded
    if drop:
        excl = hops.excluded_cells(obs, polygons)
        for k in targets:
            targets[k] = targets[k] & ~excl
        print(f"excluded cells (exclude areas): {int(excl.sum())}; not in the graph, hops = {hops.EXCLUDED}")
    cols, edges, report = hops.compute_hops(obs, polygons, targets, cut_tears=a.cut_tears, max_edge_px=a.max_edge_px,
                                            cut_classes=cut_classes, drop_excluded=drop)
    pairs = None
    if a.types:
        import time
        t0 = time.time()
        pairs = hops.type_pairs_by_region(obs, polygons, a.types, cut_tears=a.cut_tears, max_edge_px=a.max_edge_px,
                                          n_perm=a.n_perm, min_cells=a.min_type_cells, cut_classes=cut_classes,
                                          drop_excluded=drop)
        print(f"type pairs: {a.types}, {pairs.type_a.nunique()} types, {len(pairs)} rows, "
              f"{a.n_perm} shuffles, {time.time() - t0:.1f} s")
    out = adata.copy()
    for c in cols:
        out.obs[c] = cols[c].to_numpy()
    out.uns["hops"] = {"source_annotations": os.path.abspath(a.annotations), "targets": info,
                       "parameters": {k: ("" if v is None else v) for k, v in report["parameters"].items()},
                       "warnings": report["warnings"]}
    stem = a.out[:-5] if a.out.endswith(".h5ad") else a.out
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    out.write_h5ad(a.out + ".part")
    os.replace(a.out + ".part", a.out)
    edges.to_csv(stem + "_hop_edges.csv", index=False)
    pd.DataFrame(report["per_region"]).to_csv(stem + "_hop_regions.csv", index=False)
    if pairs is not None:
        pairs.to_csv(stem + "_type_pairs.csv", index=False)

    for k, d in info.items():
        h = cols[f"hops_to_{k}"]
        print(f"target {k}: {d}: {int(targets[k].sum())} cells; hops median {np.median(h[h >= 0]) if (h >= 0).any() else 'NA'}, "
              f"max {h.max()}, unreachable {(h < 0).sum()}")
    for r in report["per_region"]:
        print(f"  {r['unique_region']}: {r['n_cells']} cells ({r['n_excluded']} excluded), {r['n_edges']} edges, "
              f"cut by areas {r['n_cut_lumen']}, exclude areas {r['n_cut_exclude']}, background {r['n_cut_background']}, "
              f"tear {r['n_cut_tear']}, length {r['n_cut_length']}; isolated cells {r['n_isolated_cells']}")
    for w in report["warnings"]:
        print("WARNING:", w)

    if not a.no_qc and pairs is not None:
        for r in pd.unique(reg):
            png = hops.type_pair_figure(pairs, r, os.path.join(stem + "_hops_qc", f"{r}_type_pairs.png"),
                                        title=f"{r.rsplit('_', 1)[-1]}: hops from type A to the nearest type B"
                                              + (f" ({a.n_perm} label shuffles)" if a.n_perm else ""))
            print("QC figure", png)
    if not a.no_qc:
        images = {}
        if a.images:
            for f in glob.glob(os.path.join(glob.escape(a.images), "**", "*.ome.tif"), recursive=True):
                images[os.path.basename(f)[:-len(".ome.tif")]] = f
        for r in pd.unique(reg):
            for k in targets:
                png = hops.qc_figure(r, obs, cols, edges, polygons, k,
                                     os.path.join(stem + "_hops_qc", f"{r}_{k}.png"), image_path=images.get(r),
                                     cut_classes=cut_classes,
                                     title=f"{r}: hops to {k} ({info[k]})")
                print("QC figure", png)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
