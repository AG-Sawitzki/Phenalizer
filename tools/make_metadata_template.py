#!/usr/bin/env python3
"""Check a metadata file, or write a one-off empty copy (one row per region) from the region offsets.

The live metadata file is ``<root_path>/metadata.csv``: notebook 01 creates and extends it
(``tissue_extraction.metadata_csv: true``; tools/metadata_sheet.py master does the same by hand). This tool
no longer keeps a metadata_template.csv.

``--check FILE``: region not a plain whole number (Excel dates, "7.0"), region_type other than data/control,
unique_region not qptiff_file + _reg + region, regions listed twice; for a metadata.csv made by 01 also a
separator or encoding other than the one 01 wrote. Exit code 1 if there is a problem.

``--crops DIR --out FILE``: a fresh copy with qptiff_file, region, unique_region, tma and the empty managed
columns (tissue_type, seg_category, region_type), e.g. to send to someone. Never called metadata.csv, never
over an existing file (``--force`` replaces it).

    python tools/make_metadata_template.py --check <root_path>/metadata.csv
    python tools/make_metadata_template.py --crops <01_tissue_extract> --out regions_TMA5.csv --only TMA5
"""
import argparse
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
# the code lives in phenalizer/metadata_sheet.py; same names as before
from phenalizer.metadata_sheet import (ALLOWED, DEFAULT_COLUMNS, KEY_COLUMNS, OFFSETS_SUFFIX,  # noqa: E402,F401
                                       check, offsets_files, template, tma_of, write)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crops", help="folder with the <slide>_region_offsets.csv files")
    ap.add_argument("--out")
    ap.add_argument("--check", metavar="FILE", help="check a filled file instead of writing a copy")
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
    paths = offsets_files(args.crops)
    if not paths:
        sys.exit(f"ERROR: no *{OFFSETS_SUFFIX} in {args.crops}")
    df = template(paths, args.columns, args.only)
    write(df, args.out, args.force)
    per = df.groupby("tma", sort=False).size()
    print(f"{len(df)} regions of {df.qptiff_file.nunique()} slides -> {args.out}")
    print("  " + ", ".join(f"{t} {n}" for t, n in per.items()))


if __name__ == "__main__":
    main()
