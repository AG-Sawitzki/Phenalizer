#!/usr/bin/env python3
"""Map QuPath annotations (GeoJSON per region) onto the cells of an h5ad and write a copy.

Input: ``--annotations`` = the ``annotations_geojson/`` folder from ``tools/qupath/export_annotations.groovy``
(``<unique_region>.geojson`` + ``export_summary.csv``), and an h5ad with ``obs`` ``unique_region``, ``x``, ``y``
(03.1 or 04 output). The input h5ad is only read.

Output (``--out``, must differ from the input; an existing file needs ``--overwrite``):
    <out>.h5ad                          copy with obs columns ann_* and uns["annotations"]
    <out stem>_annotation_issues.csv    reader issues (one row per problem)
    <out stem>_annotation_regions.csv   cells, polygons and overlaps per region
    <out stem>_annotation_counts.csv    cells per column value (annotated regions only)
    <out stem>_annotation_tears.csv     per tear line: does it separate cells, its extensions and the cells they pass
    <out stem>_qc/<unique_region>.png   QC figure: annotations (on DAPI with --images), cells by piece,
                                        architecture, pathology; excluded cells as x

Columns and rules: see phenalizer/annotations.py. Examples:

    python tools/import_annotations.py --h5ad in.h5ad --annotations annotations_geojson --out out.h5ad
    python tools/import_annotations.py ... --annotated-regions <slide>_reg003 <slide>_reg007 \\
        --classes projects/TopGut_PCF_analysis/qupath_classes.csv --order architecture:lumen,mucosa
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import annotations as ann  # noqa: E402


def read_list(path):
    with open(path) as f:
        return [ln.split("#")[0].strip() for ln in f if ln.split("#")[0].strip()]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, help="input h5ad (only read)")
    ap.add_argument("--annotations", required=True, help="folder with <unique_region>.geojson (+ export_summary.csv)")
    ap.add_argument("--out", required=True, help="output h5ad (copy)")
    ap.add_argument("--annotated-regions", nargs="*", default=[],
                    help="regions looked at with nothing drawn (count as annotated)")
    ap.add_argument("--annotated-regions-file", help="same, one region per line (# comments)")
    ap.add_argument("--classes", help="projects/<name>/qupath_classes.csv (default: built-in gut scheme)")
    ap.add_argument("--order", action="append", default=[], metavar="LAYER:LABEL,LABEL,...",
                    help="overlap rule for one area layer, highest first (default: row order of --classes); repeatable")
    ap.add_argument("--near-tear-px", type=float, default=ann.NEAR_TEAR_PX,
                    help="ann_integrity_tear: within this distance of a tear line (default %(default)s)")
    ap.add_argument("--no-extend-tears", action="store_true",
                    help="do not extend tear lines to the frame (a tear must then cut by itself)")
    ap.add_argument("--pixel-center", type=float, default=ann.PIXEL_CENTER,
                    help="added to obs x, y before the polygon test (default %(default)s)")
    ap.add_argument("--images", help="folder with <unique_region>.ome.tif (also in subfolders): DAPI in the QC figure")
    ap.add_argument("--no-qc", action="store_true", help="no QC figures")
    ap.add_argument("--overwrite", action="store_true", help="replace an existing --out")
    a = ap.parse_args(argv)

    import anndata as ad
    if os.path.abspath(a.out) == os.path.abspath(a.h5ad) or (
            os.path.exists(a.out) and os.path.samefile(a.out, a.h5ad)):
        sys.exit("ERROR: --out is the input file; the input is never overwritten")
    if os.path.exists(a.out) and not a.overwrite:
        sys.exit(f"ERROR: {a.out} exists (use --overwrite)")
    if not os.path.isdir(a.annotations):
        sys.exit(f"ERROR: {a.annotations} is not a folder")
    regions = list(a.annotated_regions) + (read_list(a.annotated_regions_file) if a.annotated_regions_file else [])

    scheme = ann.read_class_scheme(a.classes) if a.classes else ann.DEFAULT_SCHEME
    orders = {}
    for o in a.order:
        layer, _, labels = o.partition(":")
        if layer not in scheme.area_layers or not labels:
            sys.exit(f"ERROR: --order {o!r}: give LAYER:LABEL,LABEL with an area layer of the scheme {list(scheme.area_layers)}")
        orders[layer] = [x.strip() for x in labels.split(",") if x.strip()]
    print(f"class scheme: {scheme.source}; area layers {list(scheme.area_layers)}")
    adata = ad.read_h5ad(a.h5ad)
    out, report, tables = ann.annotate_adata(
        adata, a.annotations, annotated_regions=regions, copy=False,
        orders=orders, scheme=scheme,
        pixel_center=a.pixel_center, near_tear_px=a.near_tear_px, extend_tears=not a.no_extend_tears,
        return_geometry=not a.no_qc)
    stem = a.out[:-5] if a.out.endswith(".h5ad") else a.out
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    tmp = a.out + ".part"
    out.write_h5ad(tmp)
    os.replace(tmp, a.out)

    import pandas as pd
    tables["issues"].to_csv(stem + "_annotation_issues.csv", index=False)
    pd.DataFrame(report["per_region"]).to_csv(stem + "_annotation_regions.csv", index=False)
    pd.DataFrame(report["tears"], columns=["unique_region", "feature_id", "separates", "n_pieces_without",
                                           "extensions", "extension_cells_passed", "crosses_itself"]).to_csv(stem + "_annotation_tears.csv", index=False)
    rows = [{"column": c, "value": v, "n_cells": k} for c, d in report["counts"].items() for v, k in d.items()]
    pd.DataFrame(rows, columns=["column", "value", "n_cells"]).to_csv(stem + "_annotation_counts.csv", index=False)

    print(f"{report['n_cells']} cells, {report['n_cells_annotated_regions']} in "
          f"{len(report['regions_annotated'])} annotated region(s); "
          f"{len(report['regions_not_annotated'])} region(s) not annotated")
    for c, d in report["counts"].items():
        print(f"  {c}: " + ", ".join(f"{v}={k}" for v, k in d.items()))
    for name, d in report["overlaps"].items():
        if d:
            print(f"  overlap {name}: " + ", ".join(f"{k}={v}" for k, v in d.items()))
    for w in report["warnings"]:
        print(f"WARNING: {w}")
    if len(tables["issues"]):
        print(f"{len(tables['issues'])} reader issue(s): "
              + ", ".join(f"{k}={v}" for k, v in tables["issues"]["kind"].value_counts().items()))
    if not a.no_qc:
        import glob
        images = {}
        if a.images:
            for f in glob.glob(os.path.join(glob.escape(a.images), "**", "*" + ".ome.tif"), recursive=True):
                images[os.path.basename(f)[:-len(".ome.tif")]] = f
        qc_dir = stem + "_qc"
        cols = out.obs[[c for c in scheme.obs_columns]]
        for reg in report["regions_annotated"]:
            png = ann.qc_figure(reg, out.obs, cols, tables["polygons"], os.path.join(qc_dir, reg + ".png"),
                                image_path=images.get(reg), geometry=report["geometry"].get(reg), scheme=scheme)
            print(f"QC figure {png}" + ("" if reg in images else " (no image found: cells only)"))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
