#!/usr/bin/env python3
"""Build and check the download folder of a QuPath annotation trial for one slide (e.g. TMA5).

<trial>/download/   <slide>/<unique_region>.ome.tif (+ .json, .display.json; written by tools/region_to_ome.py),
                    <TMA>_region_map.png, metadata_template.csv, qupath_classes.csv, create_projects.groovy,
                    export_annotations.groovy, apply_display_ranges.groovy, qupath_annotation_howto.md, README.txt
<trial>/upload/     for the annotator: GeoJSON, export_summary.csv, zipped QuPath project (no images)
<trial>/lists/      region list for the SLURM array (tools/hpc/ome_convert.sbatch)

Checks (stops on a mismatch): one slide matches the TMA; every region in <slide>_region_offsets.csv has its
crop <unique_region>.tif and there is no crop without an offsets row; the region map, the offsets and the crops
are in the same handover manifest (<slide>_handover.csv, if present). Damaged tiles come from
<slide>_corrupt_tiles.csv (written by the extractor), with the region position checked against the offsets.

    python tools/prepare_annotation_trial.py prepare --tma TMA5 --crops <01_tissue_extract> --qptiff-dir <qptiff> --trial <dir>
    python tools/prepare_annotation_trial.py status  --tma TMA5 --crops <01_tissue_extract> --qptiff-dir <qptiff> --trial <dir>

``status`` (after the conversion): every region has .ome.tif, verified sidecar and display ranges; sizes;
README.txt is written again with the download size.
"""
import argparse
import datetime
import glob
import importlib.util
import json
import os
import re
import shutil
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from phenalizer import ome  # noqa: E402

_spec = importlib.util.spec_from_file_location("make_metadata_template", os.path.join(REPO, "tools", "make_metadata_template.py"))
mmt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mmt)

SCRIPTS = ["tools/qupath/create_projects.groovy", "tools/qupath/export_annotations.groovy",
           "tools/qupath/apply_display_ranges.groovy", "docs/qupath_annotation_howto.md"]
CLASSES = "projects/TopGut_PCF_analysis/qupath_classes.csv"
PURGE_DAYS = 13


class TrialError(RuntimeError):
    pass


def find_slide(crops, tma):
    hits = sorted(glob.glob(os.path.join(glob.escape(crops), f"*_{tma}_*{mmt.OFFSETS_SUFFIX}")))
    if len(hits) != 1:
        raise TrialError(f"{len(hits)} offsets files match *_{tma}_*{mmt.OFFSETS_SUFFIX} in {crops}: {hits}")
    return os.path.basename(hits[0])[: -len(mmt.OFFSETS_SUFFIX)]


def check_crops(crops, stem):
    """Offsets table; stops if a region has no crop or a crop has no offsets row."""
    off = pd.read_csv(os.path.join(crops, stem + mmt.OFFSETS_SUFFIX))
    regions = set(off["region"].astype(str))
    tifs = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(glob.escape(crops), f"{glob.escape(stem)}_reg[0-9]*.tif"))}
    missing, extra = sorted(regions - tifs), sorted(tifs - regions)
    if missing or extra:
        raise TrialError(f"{stem}: crops without offsets row {extra}; offsets rows without crop {missing}")
    return off.sort_values("region_id").reset_index(drop=True)


def check_manifest(crops, stem, files):
    """The given files are listed in <stem>_handover.csv (same handover). Returns a note."""
    man = os.path.join(crops, f"{stem}_handover.csv")
    if not os.path.isfile(man):
        return f"no handover manifest ({os.path.basename(man)}): map, offsets and crops not checked as one handover"
    listed = set(pd.read_csv(man)["file"].map(os.path.basename))
    absent = [f for f in files if f not in listed]
    if absent:
        raise TrialError(f"{man}: not in the handover manifest: {absent[:5]}{' ...' if len(absent) > 5 else ''}")
    return f"map, offsets and all {len(files) - 2} crops are in the handover manifest {os.path.basename(man)}"


def damaged_tiles(crops, stem, off, channels):
    """Rows of <stem>_corrupt_tiles.csv with channel name and region box, checked against the offsets."""
    path = os.path.join(crops, f"{stem}_corrupt_tiles.csv")
    if not os.path.isfile(path):
        return pd.DataFrame(), "no corrupt_tiles.csv: no damaged tiles logged by the extractor"
    ct = pd.read_csv(path)
    o = off.set_index("region_id")
    rows = []
    for _, r in ct.iterrows():
        rid = int(r["region_id"])
        ox, oy = int(o.loc[rid, "x"]), int(o.loc[rid, "y"])
        x0, y0 = int(r["slide_x0"]) - ox, int(r["slide_y0"]) - oy
        if "region_x0" in r and (int(r["region_x0"]), int(r["region_y0"])) != (x0, y0):
            raise TrialError(f"{path}: region position of tile {r['tile']} differs from the offsets")
        page = int(r["page"])
        rows.append(dict(unique_region=f"{stem}_reg{rid:03d}", region=rid, page=page,
                         channel=channels[page] if page < len(channels) else "?", tile=int(r["tile"]),
                         region_x0=x0, region_x1=x0 + int(r["slide_x1"]) - int(r["slide_x0"]),
                         region_y0=y0, region_y1=y0 + int(r["slide_y1"]) - int(r["slide_y0"]),
                         error=str(r.get("error", ""))[:60]))
    return pd.DataFrame(rows), f"{len(rows)} damaged tile(s) from {os.path.basename(path)}"


def status(trial, stem, off):
    odir = os.path.join(trial, "download", stem)
    done = display = 0
    size = 0
    missing = []
    for name in off["region"]:
        o, side = ome.ome_paths(odir, name)
        if os.path.isfile(o):
            size += os.path.getsize(o)
        if ome.is_done(odir, name):         # .ome.tif + sidecar with verified: true, size as recorded
            done += 1
        else:
            missing.append(name)
        if os.path.isfile(ome.display_path(odir, name)):
            display += 1
    other = sum(os.path.getsize(p) for p in glob.glob(os.path.join(trial, "download", "*")) if os.path.isfile(p))
    other += sum(os.path.getsize(p) for p in glob.glob(os.path.join(odir, "*.json")))
    return dict(n=len(off), done=done, display=display, ome_bytes=size, other_bytes=other,
                missing=missing)


def readme(tma, stem, trial, off, tiles, notes, st, archive):
    g = 2 ** 30
    lines = [
        f"QuPath annotation trial {tma}  ({stem})",
        f"Written {datetime.date.today().isoformat()} by tools/prepare_annotation_trial.py",
        "",
        f"!! This folder is on SCRATCH: files are PURGED after {PURGE_DAYS} days. Download what you need soon.",
        "!! Uploads are copied to work (" + archive + ") by us right after each upload; tell us when you upload.",
        "",
        "download/",
        f"  {stem}/   {len(off)} regions: <unique_region>.ome.tif (102 channels, named and coloured, DAPI blue),",
        "             <unique_region>.json (slide offset, pixel size, channels; keep it next to the image),",
        "             <unique_region>.display.json (display ranges, set by create_projects.groovy)",
        f"  {tma}_region_map.png      region numbers on the slide (= the number in the image name, regNNN)",
        "  metadata_template.csv      one row per region: fill in the empty columns for the regions you annotate",
        "  qupath_classes.csv         annotation classes (set CLASSES_FILE in create_projects.groovy to it)",
        "  create_projects.groovy     builds the QuPath project from your local copy of the images",
        "  export_annotations.groovy  writes one GeoJSON per region + export_summary.csv",
        "  apply_display_ranges.groovy  only if display ranges need setting again",
        "  qupath_annotation_howto.md the how-to (steps 1-6)",
        "upload/",
        f"  put here: the GeoJSON files, export_summary.csv, metadata_{tma}.csv (the filled template),",
        "            the zipped QuPath project folder (no images)",
        "",
        "Image name = unique_region = <slide>_regNNN; NNN is the region number on the region map.",
        "",
    ]
    if st["ome_bytes"]:
        lines += [f"Download size: {st['ome_bytes'] / g:.1f} GiB for the {st['done']} images "
                  f"(+ {st['other_bytes'] / 2**20:.1f} MiB other files). Status: {st['done']}/{st['n']} converted and verified.", ""]
    if len(tiles):
        lines += ["Damaged tiles (unreadable in the qptiff; filled with 0 = black square in that one channel only):"]
        for _, t in tiles.iterrows():
            lines.append(f"  reg{t.region:03d}  channel {t.channel} (page {t.page}), region pixels x {t.region_x0}-{t.region_x1}, "
                         f"y {t.region_y0}-{t.region_y1}")
        lines += ["  Other channels there are fine. Do not read that patch as 'no signal' in that channel.", ""]
    else:
        lines += ["Damaged tiles: none logged.", ""]
    lines += ["Checks: " + "; ".join(notes)]
    return "\n".join(lines) + "\n"


def copy_if_changed(src, dst):
    if os.path.isfile(dst) and open(src, "rb").read() == open(dst, "rb").read():
        return False
    shutil.copy2(src, dst + ".part")
    os.replace(dst + ".part", dst)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=("prepare", "status"))
    ap.add_argument("--tma", required=True, help="e.g. TMA5")
    ap.add_argument("--crops", required=True)
    ap.add_argument("--qptiff-dir", required=True, help="folder with channelnames.txt")
    ap.add_argument("--trial", required=True, help="trial folder for this TMA, e.g. .../annotation_trial/TMA5")
    ap.add_argument("--archive", default="(archive folder on work)")
    args = ap.parse_args()

    stem = find_slide(args.crops, args.tma)
    off = check_crops(args.crops, stem)
    # channel names of this slide from its qptiff (the instrument's name per page); channelnames.txt is not the
    # page order of every slide (TMA1/TMA2 differ in pages 62-95 from TMA3-10, see tools/check_channel_order.py)
    channels = ome.qptiff_biomarkers(os.path.join(args.qptiff_dir, f"{stem}.qptiff"))
    txt = ome.read_channelnames(os.path.join(args.qptiff_dir, "channelnames.txt"))
    order_note = ("channel order = channelnames.txt" if channels == txt else
                  f"channel order differs from channelnames.txt in {sum(a != b for a, b in zip(channels, txt))} pages: "
                  "the images use this slide's own qptiff names")
    map_src = os.path.join(args.crops, f"{stem}_region_map.png")
    if not os.path.isfile(map_src):
        raise TrialError(f"no region map {map_src}")
    notes = [f"{len(off)} regions in {stem}{mmt.OFFSETS_SUFFIX}, a crop for each, no other crops"]
    notes.append(check_manifest(args.crops, stem, [os.path.basename(map_src), stem + mmt.OFFSETS_SUFFIX]
                                + [r + ".tif" for r in off["region"]]))
    tiles, tnote = damaged_tiles(args.crops, stem, off, channels)
    notes.append(tnote)
    notes.append(order_note)
    dl, up, lists = (os.path.join(args.trial, d) for d in ("download", "upload", "lists"))

    if args.action == "prepare":
        for d in (dl, up, lists, os.path.join(dl, stem)):
            os.makedirs(d, exist_ok=True)
        changed = [n for s, n in [(map_src, f"{args.tma}_region_map.png"), (os.path.join(REPO, CLASSES), "qupath_classes.csv")]
                   + [(os.path.join(REPO, p), os.path.basename(p)) for p in SCRIPTS]
                   if copy_if_changed(s, os.path.join(dl, n))]
        meta_out = os.path.join(dl, "metadata_template.csv")
        meta = mmt.template([os.path.join(args.crops, stem + mmt.OFFSETS_SUFFIX)], only=[args.tma])
        if os.path.exists(meta_out):
            old = pd.read_csv(meta_out, dtype=str, keep_default_na=False)
            if not old[["unique_region"]].equals(meta[["unique_region"]].astype(str)):
                raise TrialError(f"{meta_out} exists with other regions; not overwritten (it may hold entries)")
            print(f"{meta_out}: kept (same regions)")
        else:
            mmt.write(meta, meta_out)
            changed.append("metadata_template.csv")
        with open(os.path.join(lists, f"ome_{args.tma}.txt"), "w") as f:
            f.write("".join(r + "\n" for r in off["region"]))
        print(f"{stem}: {len(off)} regions; written/updated in download/: {changed or 'nothing'}")
        print(f"region list: {os.path.join(lists, f'ome_{args.tma}.txt')}")

    st = status(args.trial, stem, off)
    with open(os.path.join(dl, "README.txt"), "w") as f:
        f.write(readme(args.tma, stem, args.trial, off, tiles, notes, st, args.archive))
    for n in notes:
        print("check:", n)
    if len(tiles):
        print("damaged tiles:\n" + tiles.drop(columns="unique_region").to_string(index=False))
    print(f"OME-TIFFs: {st['done']}/{st['n']} converted and verified, {st['display']}/{st['n']} with display ranges, "
          f"{st['ome_bytes'] / 2**30:.1f} GiB")
    if args.action == "status" and st["missing"]:
        print(f"not done ({len(st['missing'])}): {st['missing'][:8]}{' ...' if len(st['missing']) > 8 else ''}")
        sys.exit(1)


if __name__ == "__main__":
    try:
        main()
    except TrialError as e:
        sys.exit(f"ERROR: {e}")
