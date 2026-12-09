#!/usr/bin/env python3
"""Hand checked crops over from the staging folder (e.g. scratch) to their final folder (storage).

For one slide (``--slide <file stem>``): every staging file that starts with the stem (region TIFFs,
region map, offsets, corrupt-tile log, preview) is copied to the final folder as ``<name>.part``, its
sha256 is compared with the staging file, and only then renamed to ``<name>``. A manifest
(``<stem>_handover.csv``: file, bytes, sha256) is written next to the files in the final folder.

Staging manifest
----------------
Notebook 01 writes ``<stem>_handover.csv`` next to the crops it writes (the staging folder too). When it is
there, every copied file it lists is also checked against it (size, sha256). A difference means the staging
file changed after the extraction: it is printed as a WARNING, and the copy goes on.

Files already in the final folder
---------------------------------
* identical to the staging file: left as they are (not copied again);
* same name, other content (e.g. old crops with the old numbering): listed, then overwritten;
* files of this slide that are not in the staging folder (e.g. a region the new ``regions`` spec leaves out, or
  numbers the old cut-offs found and the new ones do not): listed and left as they are (not in the new manifest);
  with ``--remove-stale`` they are deleted, after every copied file was verified.
The tool warns, it never blocks the copy; segstate (step 02) notices which crops changed.

Stops only if the final file system has not enough free space for the copy. Deletes the staging copy (and the
staging manifest) only with ``--delete-staging``, and only after every file was verified.

Usage
-----
    python tools/handover_crops.py --staging <dir> --final <dir> --slide <stem> [--dry-run] [--delete-staging]
                                   [--remove-stale]
"""
import argparse
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import extract as ex  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--staging", required=True)
    ap.add_argument("--final", required=True)
    ap.add_argument("--slide", required=True, help="file stem of the slide, e.g. 20260803_..._TMA5_Scan1.er")
    ap.add_argument("--dry-run", action="store_true", help="only list what would be copied")
    ap.add_argument("--delete-staging", action="store_true", help="delete the staging files after verification")
    ap.add_argument("--remove-stale", action="store_true",
                    help="delete the files of this slide in the final folder that are not in the staging folder "
                         "(after verification)")
    a = ap.parse_args(argv)

    manifest_name = os.path.basename(ex.manifest_path(a.staging, a.slide))
    files = sorted(f for f in os.listdir(a.staging)
                   if f.startswith(a.slide + "_") and os.path.isfile(os.path.join(a.staging, f))
                   and not f.endswith(".part") and f != manifest_name)
    if not files:
        sys.exit(f"ERROR: no files of {a.slide} in {a.staging}")
    n_tif = sum(f.endswith(".tif") for f in files)
    size = sum(os.path.getsize(os.path.join(a.staging, f)) for f in files)
    print(f"{a.slide}: {len(files)} files ({n_tif} region TIFFs), {size / 1e9:.1f} GB")

    # the staging manifest of notebook 01, if there is one
    expected = ex.read_manifest(a.staging, a.slide)
    warnings = []
    if expected is None:
        print(f"no {manifest_name} in the staging folder: the copy is checked against the staging files only")
    else:
        print(f"staging manifest: {len(expected)} files")
        for f in sorted(set(expected) - set(files)):
            warnings.append(f"{f}: in the staging manifest, but not in the staging folder")
        for f in files:
            if f in expected and expected[f][0] != os.path.getsize(os.path.join(a.staging, f)):
                warnings.append(f"{f}: size differs from the staging manifest (changed after the extraction?)")

    os.makedirs(a.final, exist_ok=True)
    existing = [f for f in os.listdir(a.final)
                if f.startswith(a.slide + "_") and f != manifest_name and not f.endswith(".part")
                and os.path.isfile(os.path.join(a.final, f))]
    staged = set(files)
    others = sorted(f for f in existing if f not in staged)
    h_src = {}

    def src_hash(f):
        if f not in h_src:
            h_src[f] = ex.sha256_file(os.path.join(a.staging, f))
        return h_src[f]

    same_name = [f for f in existing if f in staged]
    differing = sorted(f for f in same_name
                       if os.path.getsize(os.path.join(a.final, f)) != os.path.getsize(os.path.join(a.staging, f))
                       or ex.sha256_file(os.path.join(a.final, f)) != src_hash(f))
    identical = [f for f in same_name if f not in differing]
    if differing:
        print(f"{len(differing)} file(s) of this slide in {a.final} differ from the staging files, overwriting:")
        for f in differing:
            print("   ", f)
    if others:
        what = "removed after the copy (--remove-stale)" if a.remove_stale else "left as they are"
        print(f"{len(others)} file(s) of this slide in {a.final} are not in the staging folder, {what}:")
        for f in others:
            print("   ", f)
        if not a.remove_stale:
            print("    (--remove-stale deletes them after the copy)")

    todo = [f for f in files if f not in identical]
    # space: each copy replaces the file of the same name; the largest .part exists next to its old file
    sizes = {f: os.path.getsize(os.path.join(a.staging, f)) for f in todo}
    need = sum(max(0, sizes[f] - (os.path.getsize(os.path.join(a.final, f)) if f in differing else 0)) for f in todo)
    need += max(sizes.values(), default=0)
    free = shutil.disk_usage(a.final).free
    print(f"to copy: {len(todo)} files ({len(differing)} overwrite), {sum(sizes.values()) / 1e9:.1f} GB; "
          f"already there and identical: {len(identical)}; free in final: {free / 1e12:.2f} TB")
    if need > free:
        sys.exit("ERROR: not enough free space in the final folder. Nothing was copied.")
    if a.dry_run:
        for f in todo:
            print("  would overwrite" if f in differing else "  would copy", f)
        if a.remove_stale:
            for f in others:
                print("  would remove", f)
        for w in warnings:
            print("WARNING:", w)
        return 0

    rows = []
    for f in files:
        src, dst = os.path.join(a.staging, f), os.path.join(a.final, f)
        h = src_hash(f)
        if f in todo:
            tmp = dst + ".part"
            shutil.copyfile(src, tmp)
            if ex.sha256_file(tmp) != h:
                os.remove(tmp)
                sys.exit(f"ERROR: sha256 differs after copying {f}; removed the copy. Staging files kept.")
            os.replace(tmp, dst)
            print(f"  copied + verified {f}", flush=True)
        if expected is not None and f in expected and expected[f][1] != h:
            warnings.append(f"{f}: sha256 differs from the staging manifest (changed after the extraction?)")
        rows.append(dict(file=f, bytes=os.path.getsize(dst), sha256=h))
    manifest = ex.write_manifest(a.final, a.slide, rows)
    print(f"all {len(rows)} files verified in {a.final}; manifest {manifest}")
    if a.remove_stale:
        for f in others:
            os.remove(os.path.join(a.final, f))
            print(f"  removed stale {f}")
    for w in warnings:
        print("WARNING:", w)
    if a.delete_staging:
        for f in files + ([manifest_name] if expected is not None else []):
            os.remove(os.path.join(a.staging, f))
        print(f"deleted the {len(files)} staging files" + (" and the staging manifest" if expected is not None else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
