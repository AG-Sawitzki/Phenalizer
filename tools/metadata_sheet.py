#!/usr/bin/env python3
"""The live <root_path>/metadata.csv: create/extend it, cut a TMA's worksheet, merge a filled worksheet back.

    # a) what notebook 01 does at the end (tissue_extraction.metadata_csv: true), e.g. for slides extracted before
    python tools/metadata_sheet.py master --crops <01_tissue_extract> --root <root_path>

    # b) the slide's rows of the master, as a copy to view and fill in
    python tools/metadata_sheet.py worksheet --tma TMA5 --crops <01_tissue_extract> --root <root_path> --out <download>/TMA5_metadata.csv

    # c) check a filled worksheet and merge it (fill empty cells, add columns/regions; never overwrite)
    python tools/metadata_sheet.py merge --tma TMA5 --crops <01_tissue_extract> --root <root_path> --upload <upload>/TMA5_metadata.csv

Every write of metadata.csv: lock, backup metadata.csv.bak_<YYYYMMDD-HHMM>, report
metadata_merge_<TMA|01>_<YYYYMMDD-HHMM>.csv next to it. Exit code 1: check failed, slide renumbered, master
changed meanwhile, or conflicts (master values kept; see the report). Code: phenalizer/metadata_sheet.py.

--settings <projects/<name>/settings.yaml> (or PHENALIZER_SETTINGS): with a metadata section, ``master`` adds its
columns, fills seg_model (and every column with new_rows) in empty cells and writes metadata_columns.txt; ``merge``
checks the upload against it first. Without one: no checks against settings (as before).
"""
import argparse
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from phenalizer import metadata_sheet as ms  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=("master", "worksheet", "merge"))
    ap.add_argument("--crops", required=True, help="folder with <slide>_region_offsets.csv")
    ap.add_argument("--root", required=True, help="root_path: metadata.csv and its sidecars")
    ap.add_argument("--tma", help="worksheet/merge: the slide whose name contains _<tag>_, e.g. TMA5")
    ap.add_argument("--out", help="worksheet: where to write it")
    ap.add_argument("--upload", help="merge: the filled worksheet")
    ap.add_argument("--settings", default=os.environ.get("PHENALIZER_SETTINGS"),
                    help="the project's settings.yaml (metadata section); default $PHENALIZER_SETTINGS")
    a = ap.parse_args()
    master = os.path.join(a.root, ms.MASTER_NAME)
    try:
        settings = ms.load_settings(a.settings)
        if a.action == "master":
            r = ms.update_master(a.root, ms.offsets_files(a.crops), settings=settings)
            print(r["note"])
            if r["dictionary"]:
                print(f"  columns: {r['dictionary']}")
            if r["report"]:
                print(f"  report: {r['report']}" + (f"; backup: {r['backup']}" if r["backup"] else ""))
            return 0
        if not a.tma:
            ap.error(f"{a.action} needs --tma")
        stem = ms.slide_of(a.crops, a.tma)
        offsets = os.path.join(a.crops, stem + ms.OFFSETS_SUFFIX)
        if a.action == "worksheet":
            if not a.out:
                ap.error("worksheet needs --out")
            df, note = ms.worksheet(stem, offsets, master)
            ms.write(df, a.out, force=True)
            print(f"{a.out}: {note}")
            return 0
        if not a.upload:
            ap.error("merge needs --upload")
        r = ms.merge_upload(master, a.upload, stem, a.tma, offsets, settings=settings)
    except ms.SheetError as e:
        print(f"ERROR: {e}")
        return 1
    print(f"merged {a.upload} into {master}: {r['filled']} cells filled, "
          f"{r['added_columns']} columns and {r['added_rows']} regions added, {r['conflicts']} conflicts")
    print(f"  backup: {r['backup'] or '(none: master unchanged)'}; master written: {r['master_written']}")
    print(f"  report: {r['report']}")
    if r["conflicts"]:
        print("  CONFLICTS: filled values in the master differ from the upload; the master values were kept.\n"
              "  Read the report and correct the master (or the worksheet) by hand.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
