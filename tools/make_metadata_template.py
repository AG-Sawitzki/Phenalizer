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

The output is never called metadata.csv. An existing template is updated, not replaced: new regions and
columns are added, values already in it are kept (``--force`` replaces a template, never a metadata.csv).
The filled worksheets of the annotators go into metadata.csv with tools/metadata_sheet.py merge.

    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <root_path>/metadata_template.csv
    python tools/make_metadata_template.py --crops <01_tissue_extract> --out <trial>/download/metadata_template.csv --only TMA5
    python tools/make_metadata_template.py --check <filled metadata.csv>
"""
import argparse
import glob
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
# the code lives in phenalizer/metadata_sheet.py (notebook 01 uses it too); same names as before
from phenalizer.metadata_sheet import (ALLOWED, DEFAULT_COLUMNS, KEY_COLUMNS, OFFSETS_SUFFIX,  # noqa: E402,F401
                                       check, template, tma_of, update_template, write)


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
    if os.path.exists(args.out) and not args.force and not args.only:
        print(update_template(paths, args.out, args.columns))
        return
    df = template(paths, args.columns, args.only)
    write(df, args.out, args.force)
    per = df.groupby("tma", sort=False).size()
    print(f"{len(df)} regions of {df.qptiff_file.nunique()} slides -> {args.out}")
    print("  " + ", ".join(f"{t} {n}" for t, n in per.items()))


if __name__ == "__main__":
    main()
