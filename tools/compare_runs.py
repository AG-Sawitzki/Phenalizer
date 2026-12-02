#!/usr/bin/env python3
"""Compare the results of two runs of the pipeline on the same slides. Reads only.

Used after every change to the code or notebooks: run the test project again and compare
with the earlier results. Unless the change was meant to alter results, every line must
say "identical".

Usage
-----
    python3 tools/compare_runs.py --new <results of the new run> --old <results of the old run>

    --new       folder that holds 02_segmentation/ and 03_preprocessing/ of the new run
    --old       the same for the old run
    --new-tif   folder with the new region TIFFs (default: looked for under --new)
    --old-tif   folder with the old region TIFFs (default: looked for under --old)
    --pattern   only compare files whose name contains this text (default: all)
    --no-hash   compare region TIFFs by size only (faster)
    --new-h5ad  clustered AnnData of the new run (notebook 04), to compare cluster labels
    --old-h5ad  clustered AnnData of the old run
    --masks     also compare the Mesmer masks (masks_<region>__<seg_model>.npz, or the old seg_output_<...>.pickle,
                in 04_Mesmer_segmentation_results under 02_segmentation/ or next to it; the two formats compare
                with each other); slow for pickles, they hold the whole region image
    --map-legacy  match new names (<region>__<seg_model>_features.csv, masks_<region>__<seg_model>.npz)
                with old names (<region>_features.csv, ...) by region: only to compare a new run with an old
                reference made before 2026-12-02. Without it, files are matched by region AND seg_model.

Needs numpy and pandas (run it in the spacec environment).
"""
import argparse
import glob
import hashlib
import os
import re
import sys

import numpy as np
import pandas as pd


def md5(path, chunk=64 * 1024 * 1024):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


MAP_LEGACY = False
SEP = "__"          # <region>__<seg_model> in the segmentation file names (phenalizer/segstate.py)


def _strip(stem):
    return stem.split(SEP, 1)[0] if MAP_LEGACY else stem


def key(path):
    """Slide name + region number (+ __<seg_model>), so several slides can be compared at once."""
    name = os.path.basename(path)
    for suffix in ("_features.csv", ".tif"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return _strip(name)


def find_tif_dir(root):
    for candidate in (os.path.join(root, "qptiff", "01_tissue_extract"), os.path.join(root, "01_tissue_extract")):
        if os.path.isdir(candidate):
            return candidate
    return None


def files(folder, ending, pattern):
    if not folder or not os.path.isdir(folder):
        return {}
    return {key(p): p for p in glob.glob(os.path.join(folder, f"*{ending}")) if pattern in os.path.basename(p)}


def find_pickles(root, pattern):
    """{region: masks file}: masks_<...>.npz (since 2026-12-02), else seg_output_<...>.pickle."""
    for d in (os.path.join(root, "02_segmentation", "04_Mesmer_segmentation_results"),
              os.path.join(root, "04_Mesmer_segmentation_results")):
        found = {}
        for prefix, ext in (("seg_output_", ".pickle"), ("masks_", ".npz")):      # npz wins
            for p in glob.glob(os.path.join(glob.escape(d), f"{prefix}*{ext}")):
                if pattern in os.path.basename(p):
                    found[_strip(os.path.basename(p)[len(prefix):-len(ext)])] = p
        if found:
            return found
    return {}


def load_masks(path):
    """{masks, ...} from a masks npz or a seg_output pickle (as phenalizer.segstate.load_masks)."""
    if path.endswith(".npz"):
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    import pickle
    with open(path, "rb") as f:
        d = pickle.load(f)
    return {k: np.squeeze(np.asarray(d[k])) for k in ("masks", "masks_nuclei", "masks_cytoplasm")
            if d.get(k) is not None}


def compare_masks(new, old, pattern):
    """masks / masks_nuclei / masks_cytoplasm of every region in both runs: equal label images?"""
    pn, po = find_pickles(new, pattern), find_pickles(old, pattern)
    print("masks files new/old:", len(pn), len(po), "| same set:", set(pn) == set(po))
    if not pn or not po:
        print("skipped: no masks npz / seg_output pickles in both runs")
        return False
    ok_all = set(pn) == set(po)
    for r in sorted(set(pn) - set(po)) + sorted(set(po) - set(pn)):
        print("  only in one run:", r)
    for r in sorted(set(pn) & set(po)):
        x, y = load_masks(pn[r]), load_masks(po[r])
        parts = []
        for k in ("masks", "masks_nuclei", "masks_cytoplasm"):
            a_, b_ = x.get(k), y.get(k)
            if a_ is None and b_ is None:
                continue
            same = a_ is not None and b_ is not None and a_.shape == b_.shape and np.array_equal(a_, b_)
            n = "" if same or a_ is None or b_ is None or a_.shape != b_.shape else f" ({int((a_ != b_).sum())} px differ)"
            parts.append(f"{k} {'identical' if same else 'DIFFERENT' + n}")
            ok_all &= bool(same)
        m = re.search(r"reg\d+", r)
        print(f"  {m.group(0) if m else r}: " + ", ".join(parts))
        del x, y
    return ok_all


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--new", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new-tif")
    ap.add_argument("--old-tif")
    ap.add_argument("--pattern", default="")
    ap.add_argument("--no-hash", action="store_true")
    ap.add_argument("--new-h5ad")
    ap.add_argument("--old-h5ad")
    ap.add_argument("--masks", action="store_true")
    ap.add_argument("--map-legacy", action="store_true")
    a = ap.parse_args()
    global MAP_LEGACY
    MAP_LEGACY = a.map_legacy
    if MAP_LEGACY:
        print("--map-legacy: new names matched with old names by region (seg_model suffix ignored)")
    all_identical = True

    print("=== 1. Region TIFFs ===")
    new_t = files(a.new_tif or find_tif_dir(a.new), ".tif", a.pattern)
    old_t = files(a.old_tif or find_tif_dir(a.old), ".tif", a.pattern)
    if not new_t or not old_t:
        print(f"skipped: region TIFFs not found (new: {len(new_t)}, old: {len(old_t)}); use --new-tif / --old-tif")
    else:
        print("regions new/old:", len(new_t), len(old_t), "| same set:", set(new_t) == set(old_t))
        same = diff = 0
        for r in sorted(set(new_t) & set(old_t)):
            ok = os.path.getsize(new_t[r]) == os.path.getsize(old_t[r])
            if ok and not a.no_hash:
                ok = md5(new_t[r]) == md5(old_t[r])
            same += ok
            diff += not ok
            if not ok:
                print("  DIFFERENT:", r)
        print("identical:", same, "| different:", diff, "(size only)" if a.no_hash else "(hash)")
        all_identical &= diff == 0 and set(new_t) == set(old_t)

    print("\n=== 2. Feature tables after segmentation ===")
    new_f = files(os.path.join(a.new, "02_segmentation"), "_features.csv", a.pattern)
    old_f = files(os.path.join(a.old, "02_segmentation"), "_features.csv", a.pattern)
    print("tables new/old:", len(new_f), len(old_f))
    rows = []
    for r in sorted(set(new_f) & set(old_f)):
        x = pd.read_csv(new_f[r], index_col=0)
        y = pd.read_csv(old_f[r], index_col=0)
        exact = x.shape == y.shape and list(x.columns) == list(y.columns) and np.array_equal(x.to_numpy(), y.to_numpy())
        maxdiff = np.nan
        if (not exact) and x.shape == y.shape:
            maxdiff = float(np.nanmax(np.abs(x.to_numpy(dtype=float) - y.to_numpy(dtype=float))))
        m = re.search(r"reg\d+", r)
        rows.append((m.group(0) if m else r, len(x), len(y), len(x) - len(y), exact, maxdiff,
                     round(x["area"].median() / y["area"].median(), 4)))
    if rows:
        res = pd.DataFrame(rows, columns=["region", "cells_new", "cells_old", "diff", "identical", "max_abs_diff", "area_ratio"])
        print(res.to_string(index=False))
        print("TOTAL cells new/old:", res.cells_new.sum(), res.cells_old.sum(),
              "| regions identical:", int(res.identical.sum()), "of", len(res))
        all_identical &= bool(res.identical.all()) and set(new_f) == set(old_f)
    else:
        print("skipped: no feature tables in both runs")

    if a.masks:
        print("\n=== 2b. Segmentation masks (masks npz / seg_output pickles) ===")
        all_identical &= compare_masks(a.new, a.old, a.pattern)

    print("\n=== 3. Preprocessed table (03) ===")
    name = "03_Metadata-mapped_pre-processed.csv"
    pn, po = os.path.join(a.new, "03_preprocessing", name), os.path.join(a.old, "03_preprocessing", name)
    if not (os.path.exists(pn) and os.path.exists(po)):
        print("skipped: table not found in both runs")
    else:
        x = pd.read_csv(pn, index_col=0)
        y = pd.read_csv(po, index_col=0)
        x.columns = x.columns.str.replace(" ", ".", regex=False)   # marker names: spaces vs dots
        y.columns = y.columns.str.replace(" ", ".", regex=False)
        print("shape new/old:", x.shape, y.shape, "| same columns:", list(x.columns) == list(y.columns),
              "| same row names:", list(x.index) == list(y.index), "(values are compared by position)")
        if set(x.columns) != set(y.columns):
            print("  only new:", sorted(set(x.columns) - set(y.columns)), "| only old:", sorted(set(y.columns) - set(x.columns)))
        cnt = pd.DataFrame({"new": x["unique_region"].value_counts(), "old": y["unique_region"].value_counts()}).fillna(0).astype(int)
        cnt["diff"] = cnt["new"] - cnt["old"]
        cnt = cnt.sort_index()
        cnt.index = [(re.search(r"reg\d+", i) or [i])[0] for i in cnt.index]
        print(cnt.T.to_string())
        num = [c for c in x.columns if c in y.columns and pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c])]
        if x.shape[0] == y.shape[0]:
            d = float(np.nanmax(np.abs(x[num].to_numpy(dtype=float) - y[num].to_numpy(dtype=float))))
            same_regions = bool((x["unique_region"].astype(str).to_numpy() == y["unique_region"].astype(str).to_numpy()).all())
            print("numeric columns compared:", len(num), "| max abs diff:", d, "| identical:", d == 0,
                  "| regions agree row by row:", same_regions)
            all_identical &= d == 0 and same_regions and list(x.columns) == list(y.columns)
        else:
            print("row counts differ, so values were not compared row by row")
            all_identical = False

    if a.new_h5ad or a.old_h5ad:
        print("\n=== 4. Cluster labels (04) ===")
        if not (a.new_h5ad and a.old_h5ad and os.path.exists(a.new_h5ad) and os.path.exists(a.old_h5ad)):
            print("skipped: give both --new-h5ad and --old-h5ad (existing files)")
            all_identical = False
        else:
            import anndata
            x = anndata.read_h5ad(a.new_h5ad, backed="r").obs
            y = anndata.read_h5ad(a.old_h5ad, backed="r").obs
            same_names = list(x.index) == list(y.index)
            print("cells new/old:", len(x), len(y), "| same cell names:", same_names)
            # Cell names changed in 03.1 (now <unique_region>_<label>), so runs from before and after
            # that change are compared by position, provided every row is in the same region.
            by_position = (not same_names and len(x) == len(y) and "unique_region" in x.columns
                           and "unique_region" in y.columns
                           and bool((x["unique_region"].astype(str).to_numpy() == y["unique_region"].astype(str).to_numpy()).all()))
            if by_position:
                print("cell names differ, regions agree row by row: labels compared by position")
            cols = [c for c in x.columns if c in y.columns and str(c).startswith(("flowSOM", "leiden", "louvain"))
                    and not str(c).endswith(("_labeled", "_tmp"))]
            if not cols:
                print("no cluster columns found in both files")
                all_identical = False
            for c in cols:
                if len(x) == len(y) and (same_names or by_position):
                    same = (x[c].astype(str).to_numpy() == y[c].astype(str).to_numpy())
                    print(f"{c}: identical labels in {int(same.sum())} of {len(same)} cells | identical: {bool(same.all())}")
                    all_identical &= bool(same.all())
                else:
                    print(f"{c}: cells differ, labels not compared cell by cell")
                    all_identical = False

    print("\nRESULT:", "IDENTICAL" if all_identical else "DIFFERENCES FOUND (see above)")
    return 0 if all_identical else 1


if __name__ == "__main__":
    sys.exit(main())
