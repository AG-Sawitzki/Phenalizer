#!/usr/bin/env python3
"""Write a metadata template (one row per region) from the extractor's <slide>_region_offsets.csv files.

Pre-filled: ``qptiff_file`` (qptiff name without .qptiff, spaces kept), ``region`` (plain number, as on the
region map), and for reading ``unique_region`` (= <qptiff_file>_reg<NNN>, the QuPath image name) and ``tma``.
Empty, to be filled in: the metadata columns (default: tissue_type, seg_category, region_type; ``--columns``
to change the list; biological columns are added by the annotator later). ``region_type`` is ``data`` or
``control`` (``--check FILE`` validates a filled file). Comma separated, readable by
phenalizer.metadata.read_metadata (a comment line would break that, so the allowed values are not in the file).
Note: read_metadata drops columns that are empty in every row, so an unfilled template reads back with the
key columns (and tma) only.

The output is never called metadata.csv and an existing file is never overwritten (``--force`` replaces a
template, never a metadata.csv): a filled metadata.csv is made from the template by hand.

    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <root_path>/metadata_template.csv
    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <trial>/download/metadata_template.csv --only TMA5
    python tools/make_metadata_template.py --check <filled metadata.csv>
"""
import argparse
import glob
import os
import re
import sys

import pandas as pd

DEFAULT_COLUMNS = ["tissue_type", "seg_category", "region_type"]
KEY_COLUMNS = ["qptiff_file", "region", "unique_region", "tma"]
ALLOWED = {"region_type": ("data", "control")}       # empty is allowed too (not filled in yet)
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


def check(path):
    """Problems of a filled template/metadata file: values outside ALLOWED, unique_region not matching
    qptiff_file + region. Returns a list of messages (empty = fine)."""
    from phenalizer.metadata import read_metadata
    raw = pd.read_csv(path, dtype=str, keep_default_na=False, sep=None, engine="python")
    problems = []
    for col, allowed in ALLOWED.items():
        if col in raw.columns:
            bad = raw.loc[~raw[col].str.strip().isin(("",) + allowed), ["unique_region", col]] if "unique_region" in raw \
                else raw.loc[~raw[col].str.strip().isin(("",) + allowed), [col]]
            for _, r in bad.iterrows():
                problems.append(f"{r.get('unique_region', '?')}: {col} = {r[col]!r} (allowed: {', '.join(allowed)} or empty)")
    meta = read_metadata(path)
    if "unique_region" in raw.columns:
        given = raw["unique_region"].str.strip().tolist()
        made = meta["unique_region"].tolist()
        problems += [f"row {i + 2}: unique_region {g!r} is not qptiff_file + _reg + region ({m!r})"
                     for i, (g, m) in enumerate(zip(given, made)) if g and g != m]
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crops", help="folder with the <slide>_region_offsets.csv files")
    ap.add_argument("--out")
    ap.add_argument("--check", metavar="FILE", help="validate a filled file instead of writing a template")
    ap.add_argument("--only", nargs="+", help="TMAs to keep, e.g. TMA5")
    ap.add_argument("--columns", nargs="+", default=DEFAULT_COLUMNS)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    if args.check:
        problems = check(args.check)
        print("\n".join(problems) if problems else f"{args.check}: fine")
        sys.exit(1 if problems else 0)
    if not (args.crops and args.out):
        ap.error("--crops and --out are required (or --check FILE)")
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
