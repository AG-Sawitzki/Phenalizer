#!/usr/bin/env python3
"""Per-TMA metadata worksheets for the annotators, and the merge of a filled worksheet into metadata.csv.

    # b) the slide's rows of the master (or of the template while there is no master yet)
    python tools/metadata_sheet.py worksheet --tma TMA5 --crops <01_tissue_extract> \\
        --master <root_path>/metadata.csv --template <root_path>/metadata_template.csv --out <download>/TMA5_metadata.csv

    # c) check a filled worksheet, back up the master, merge (fill empty cells, add columns; never overwrite)
    python tools/metadata_sheet.py merge --tma TMA5 --crops <01_tissue_extract> \\
        --master <root_path>/metadata.csv --template <root_path>/metadata_template.csv --upload <upload>/TMA5_metadata.csv

The merge writes ``metadata.csv.bak_<YYYYMMDD-HHMM>`` (only if the master changes) and the report
``metadata_merge_<TMA>_<YYYYMMDD-HHMM>.csv`` next to the master. Exit code 1 if the worksheet fails the check
(nothing written) or if there are conflicts (the master values were kept; the report lists them).
Code: phenalizer/metadata_sheet.py.
"""
import argparse
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from phenalizer import metadata_sheet as ms  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=("worksheet", "merge"))
    ap.add_argument("--tma", required=True, help="slide tag: the slide whose name contains _<tag>_, e.g. TMA5")
    ap.add_argument("--crops", required=True, help="folder with <slide>_region_offsets.csv")
    ap.add_argument("--master", required=True, help="<root_path>/metadata.csv (need not exist yet)")
    ap.add_argument("--template", help="<root_path>/metadata_template.csv")
    ap.add_argument("--out", help="worksheet: where to write it")
    ap.add_argument("--upload", help="merge: the filled worksheet")
    a = ap.parse_args()
    try:
        stem = ms.slide_of(a.crops, a.tma)
        if a.action == "worksheet":
            if not a.out:
                ap.error("worksheet needs --out")
            df, note = ms.worksheet(stem, os.path.join(a.crops, stem + ms.OFFSETS_SUFFIX), a.master, a.template)
            ms.write(df, a.out, force=True)
            print(f"{a.out}: {note}")
            return 0
        if not a.upload:
            ap.error("merge needs --upload")
        r = ms.merge_upload(a.master, a.upload, stem, a.tma, a.template)
    except ms.SheetError as e:
        print(f"ERROR: {e}")
        return 1
    print(f"merged {a.upload} into {a.master} ({r['source']}): {r['filled']} cells filled, "
          f"{r['added_columns']} columns and {r['added_rows']} regions added, {r['conflicts']} conflicts")
    print(f"  backup: {r['backup'] or '(none: master unchanged or new)'}; master written: {r['master_written']}")
    print(f"  report: {r['report']}")
    if r["conflicts"]:
        print("  CONFLICTS: filled values in the master differ from the upload; the master values were kept.\n"
              "  Read the report and correct the master (or the worksheet) by hand.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
