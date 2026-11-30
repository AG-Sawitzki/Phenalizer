#!/usr/bin/env python3
"""Write a metadata template (one row per region) from the extractor's <slide>_region_offsets.csv files.

Pre-filled: ``qptiff_file`` (qptiff name without .qptiff, spaces kept), ``region`` (plain number, as on the
region map), and for reading ``unique_region`` (= <qptiff_file>_reg<NNN>, the QuPath image name) and ``tma``.
Empty, to be filled in: the metadata columns (default: tissue_type, patient_id, condition, seg_category,
notes; ``--columns`` to change the list). Comma separated, readable by phenalizer.metadata.read_metadata.
Note: read_metadata drops columns that are empty in every row, so an unfilled template reads back with the
key columns (and tma) only.

The output is never called metadata.csv and an existing file is never overwritten (``--force`` replaces a
template, never a metadata.csv): a filled metadata.csv is made from the template by hand.

    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <root_path>/metadata_template.csv
    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <trial>/download/metadata_template.csv --only TMA5
"""
import argparse
import glob
import os
import re
import sys

import pandas as pd

DEFAULT_COLUMNS = ["tissue_type", "patient_id", "condition", "seg_category", "notes"]
OFFSETS_SUFFIX = "_region_offsets.csv"


def tma_of(stem):
    m = re.search(r"_(TMA\d+)_", stem + "_")
    return m.group(1) if m else ""


def template(offsets_paths, columns=DEFAULT_COLUMNS, only=None):
    """One row per region of every offsets file; ``only``: keep slides whose tma (e.g. "TMA5") is in it."""
    rows = []
    for path in offsets_paths:
        stem = os.path.basename(path)[: -len(OFFSETS_SUFFIX)]
        tma = tma_of(stem)
        if only and tma not in only:
            continue
        df = pd.read_csv(path)
        for name in df["region"].astype(str):
            m = re.fullmatch(re.escape(stem) + r"_reg(\d+)", name)
            if not m:
                raise ValueError(f"{path}: region {name!r} does not start with {stem}_reg")
            rows.append({"qptiff_file": stem, "region": int(m.group(1)), "unique_region": name, "tma": tma})
    if not rows:
        raise ValueError("no regions found" + (f" for {only}" if only else ""))
    out = pd.DataFrame(rows)
    if out["unique_region"].duplicated().any():
        raise ValueError(f"duplicate regions: {out.loc[out.unique_region.duplicated(), 'unique_region'].tolist()}")
    clash = [c for c in columns if c in out.columns]
    if clash:
        raise ValueError(f"metadata columns clash with the key columns: {clash}")
    for c in columns:
        out[c] = ""
    tma_num = pd.to_numeric(out["tma"].str.replace("TMA", "", regex=False), errors="coerce")
    out = out.assign(_t=tma_num).sort_values(["_t", "qptiff_file", "region"]).drop(columns="_t")
    return out.reset_index(drop=True)


def write(df, out, force=False):
    if os.path.basename(out).lower() == "metadata.csv":
        raise ValueError("refusing to write metadata.csv: the template must not replace a real metadata file")
    if os.path.exists(out) and not force:
        raise FileExistsError(f"{out} exists (--force replaces a template)")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    df.to_csv(out + ".part", index=False)
    os.replace(out + ".part", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crops", required=True, help="folder with the <slide>_region_offsets.csv files")
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="+", help="TMAs to keep, e.g. TMA5")
    ap.add_argument("--columns", nargs="+", default=DEFAULT_COLUMNS)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    paths = sorted(glob.glob(os.path.join(glob.escape(args.crops), "*" + OFFSETS_SUFFIX)))
    if not paths:
        sys.exit(f"ERROR: no *{OFFSETS_SUFFIX} in {args.crops}")
    df = template(paths, args.columns, args.only)
    write(df, args.out, args.force)
    per = df.groupby("tma", sort=False).size()
    print(f"{len(df)} regions of {df.qptiff_file.nunique()} slides -> {args.out}")
    print("  " + ", ".join(f"{t} {n}" for t, n in per.items()))


if __name__ == "__main__":
    main()
