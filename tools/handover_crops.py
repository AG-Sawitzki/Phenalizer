#!/usr/bin/env python3
"""Hand checked crops over from the staging folder (e.g. scratch) to their final folder (storage).

For one slide (``--slide <file stem>``): every staging file that starts with the stem (region TIFFs,
region map, offsets, corrupt-tile log, preview) is copied to the final folder as ``<name>.part``, its
sha256 is compared with the staging file, and only then renamed to ``<name>``. A manifest
(``<stem>_handover.csv``: file, bytes, sha256) is written next to the files in the final folder.

Safety
------
* Stops before copying anything if the final folder already holds files of this slide that are not
  byte-identical to the staging files (e.g. old crops with the old numbering: same file names, other
  regions). Clear those first; that is the user's decision, not this tool's.
* Stops if the final file system has not enough free space for the copy.
* Deletes the staging copy only with ``--delete-staging``, and only after every file was verified.

Usage
-----
    python tools/handover_crops.py --staging <dir> --final <dir> --slide <stem> [--dry-run] [--delete-staging]
"""
import argparse
import hashlib
import os
import shutil
import sys

import pandas as pd


def sha256(path, block=64 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(block)
            if not b:
                return h.hexdigest()
            h.update(b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--staging", required=True)
    ap.add_argument("--final", required=True)
    ap.add_argument("--slide", required=True, help="file stem of the slide, e.g. 20260803_..._TMA5_Scan1.er")
    ap.add_argument("--dry-run", action="store_true", help="only list what would be copied")
    ap.add_argument("--delete-staging", action="store_true", help="delete the staging files after verification")
    a = ap.parse_args()

    files = sorted(f for f in os.listdir(a.staging)
                   if f.startswith(a.slide + "_") and os.path.isfile(os.path.join(a.staging, f))
                   and not f.endswith(".part"))
    if not files:
        sys.exit(f"ERROR: no files of {a.slide} in {a.staging}")
    n_tif = sum(f.endswith(".tif") for f in files)
    size = sum(os.path.getsize(os.path.join(a.staging, f)) for f in files)
    print(f"{a.slide}: {len(files)} files ({n_tif} region TIFFs), {size / 1e9:.1f} GB")

    os.makedirs(a.final, exist_ok=True)
    existing = [f for f in os.listdir(a.final) if f.startswith(a.slide + "_") and not f.endswith("_handover.csv")]
    staged = set(files)
    clash = [f for f in existing if f not in staged]
    same_name = [f for f in existing if f in staged]
    differing = [f for f in same_name
                 if os.path.getsize(os.path.join(a.final, f)) != os.path.getsize(os.path.join(a.staging, f))
                 or sha256(os.path.join(a.final, f)) != sha256(os.path.join(a.staging, f))]
    if clash or differing:
        print(f"ERROR: {a.final} already holds {len(clash) + len(differing)} file(s) of this slide that are not "
              f"identical to the staging files (old crops?), e.g.:")
        for f in (differing + clash)[:10]:
            print("   ", f)
        sys.exit("Move or delete them first (your decision), then run this again. Nothing was copied.")
    todo = [f for f in files if f not in same_name]
    need = sum(os.path.getsize(os.path.join(a.staging, f)) for f in todo)
    free = shutil.disk_usage(a.final).free
    print(f"to copy: {len(todo)} files, {need / 1e9:.1f} GB; already there and identical: {len(same_name)}; "
          f"free in final: {free / 1e12:.2f} TB")
    if need > free:
        sys.exit("ERROR: not enough free space in the final folder. Nothing was copied.")
    if a.dry_run:
        for f in todo:
            print("  would copy", f)
        return 0

    rows = []
    for f in files:
        src, dst = os.path.join(a.staging, f), os.path.join(a.final, f)
        h_src = sha256(src)
        if f in todo:
            tmp = dst + ".part"
            shutil.copyfile(src, tmp)
            h_dst = sha256(tmp)
            if h_dst != h_src:
                os.remove(tmp)
                sys.exit(f"ERROR: sha256 differs after copying {f}; removed the copy. Staging files kept.")
            os.replace(tmp, dst)
            print(f"  copied + verified {f}", flush=True)
        rows.append(dict(file=f, bytes=os.path.getsize(dst), sha256=h_src))
    manifest = os.path.join(a.final, f"{a.slide}_handover.csv")
    pd.DataFrame(rows).to_csv(manifest, index=False)
    print(f"all {len(rows)} files verified in {a.final}; manifest {manifest}")
    if a.delete_staging:
        for f in files:
            os.remove(os.path.join(a.staging, f))
        print(f"deleted the {len(files)} staging files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
