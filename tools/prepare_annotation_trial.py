#!/usr/bin/env python3
"""Build and check the download folder of a QuPath annotation trial for one slide (e.g. TMA5).

<trial>/download/   <slide>/<unique_region>.ome.tif (+ .json, .display.json; written by tools/region_to_ome.py),
                    <TMA>_region_map.png, <TMA>_metadata.csv, qupath_classes.csv, create_projects.groovy,
                    export_annotations.groovy, apply_display_ranges.groovy, qupath_annotation_howto.md, README.txt
<trial>/upload/     for the annotator: GeoJSON, export_summary.csv, zipped QuPath project (no images)
<trial>/lists/      region list for the SLURM array (tools/hpc/ome_convert.sbatch)

<TMA>_metadata.csv (worksheet): a copy of the slide's rows of --master (<root_path>/metadata.csv, written by
notebook 01; phenalizer/metadata_sheet.py). What goes into its columns: metadata_columns.txt next to the master
(written by 01 from the settings' metadata section), copied into README.txt (METADATA COLUMNS). The filled copy comes back as upload/<TMA>_metadata.csv and is
merged into the master by annotation_trial.sh copy-uploads.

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
import json
import os
import re
import shutil
import sys

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from phenalizer import channels as chn, ome  # noqa: E402
from phenalizer import metadata_sheet as mmt  # noqa: E402


SCRIPTS = ["tools/qupath/create_projects.groovy", "tools/qupath/export_annotations.groovy",
           "tools/qupath/apply_display_ranges.groovy", "docs/qupath_annotation_howto.md"]
DEFAULT_PROJECT = "TopGut_PCF_analysis"      # projects/<project>/qupath_classes.csv (+ channel_colors.csv if any)
PURGE_DAYS = 13


QUPATH_LINES = {"images_dir": "IMAGES_DIR", "projects_dir": "PROJECTS_DIR", "classes_file": "CLASSES_FILE"}


def qupath_settings(path):
    """The qupath: section of settings.yaml (images_dir, projects_dir, classes_file); missing = empty."""
    if not path or not os.path.isfile(path):
        return {}
    import yaml
    with open(path, encoding="utf-8") as f:
        raw = yaml.safe_load(f) or {}
    sec = raw.get("qupath") or {}
    bad = sorted(set(sec) - set(QUPATH_LINES))
    if bad:
        raise TrialError(f"{path}: unknown key(s) {bad} in section 'qupath'. Known: {sorted(QUPATH_LINES)}")
    # QuPath (Groovy) wants forward slashes; Windows paths are accepted with backslashes and turned round here
    return {k: re.sub(r"\\+", "/", str(v).strip()).replace("'", "") for k, v in sec.items()
            if v is not None and str(v).strip()}


def fill_groovy(text, qp, tag):
    """create_projects.groovy with the folder lines from settings (qupath:); {tag} = the slide tag."""
    for key, var in QUPATH_LINES.items():
        if key not in qp:
            continue
        val = qp[key].replace("{tag}", tag)
        text, n = re.subn(rf"^String {var} = '[^']*'", f"String {var} = '{val}'", text, count=1, flags=re.M)
        if n != 1:
            raise TrialError(f"create_projects.groovy: no line 'String {var} = ...' to fill")
    return text


class TrialError(RuntimeError):
    pass


def find_slide(crops, tag):
    """The one slide whose offsets file name contains _<tag>_ (e.g. TMA5; TMA1 does not match TMA10)."""
    hits = sorted(glob.glob(os.path.join(glob.escape(crops), f"*_{glob.escape(tag)}_*{mmt.OFFSETS_SUFFIX}")))
    if len(hits) != 1:
        raise TrialError(f"{len(hits)} offsets files match *_{tag}_*{mmt.OFFSETS_SUFFIX} in {crops}: {hits}")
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


def what_to_do(tag, stem, project, annotator, n_channels, colored, dictionary=None, qp=None):
    """The annotator's steps (README.txt). Paths are examples on a local Windows drive."""
    qp = qp or {}
    local = qp.get("images_dir", f"D:/annotation/{tag}").replace("{tag}", tag)
    proj = qp.get("projects_dir", "D:/annotation/qupath").replace("{tag}", tag)
    classes = qp.get("classes_file", f"{local}/qupath_classes.csv").replace("{tag}", tag)
    preset = ("   These lines are filled in already (from the project's settings): check them, change them only if"
              " your folders differ." if qp else "   Set them at the top (the paths are examples):")
    return [
        "WHAT TO DO" + (f" (for {annotator})" if annotator else ""),
        "==========",
        f"1. Download this download/ folder (WinSCP) to a FAST LOCAL drive (SSD, not a network drive), e.g. {local}/",
        f"   (all {tag} regions, or a few: the 3 files of each region you want + the files next to {stem}/).",
        "   Keep <unique_region>.ome.tif, .json and .display.json of a region together, and keep the names.",
        "   Do not move the folder after step 2: the QuPath project stores where the images are.",
        "2. QuPath 0.7.0: Automate > Script editor > File > Open > create_projects.groovy.",
        preset,
        f"       String IMAGES_DIR   = '{local}'",
        f"       String PROJECTS_DIR = '{proj}'",
        f"       String CLASSES_FILE = '{classes}'   (empty: the qupath_classes.csv in or below IMAGES_DIR)",
        f"   Run. Then File > Open project > {proj}/{stem}/project.qpproj",
        "   The display ranges are set by this script; apply_display_ranges.groovy is NOT needed (only to reset them, or after new images with new colours).",
        "3. Annotate. Every annotation needs a class (classes are in the project; see qupath_annotation_howto.md).",
        "   Tears: polyline from outside the tissue to outside the tissue. All other classes: areas",
        "   (brush, wand, polygon). Save often (Ctrl+S; QuPath saves per image).",
        f"4. Fill {tag}_metadata.csv for the regions you annotated; keep the name {tag}_metadata.csv",
        ("   What goes into each column, and the allowed values: METADATA COLUMNS at the end of this file."
         if dictionary else
         "   Columns: tissue_type, seg_model, region_type (data, control or excluded)."),
        "   Write allowed values exactly as listed (case and spaces count); leave a cell empty if unsure.",
        "   seg_model is filled in already (the segmentation model of the region): change it only if we ask you to.",
        "   Do not change qptiff_file, region, unique_region. Your own extra columns are welcome. Excel is fine.",
        "   Values already filled in were entered before: correct one only by telling us (an upload never",
        "   overwrites a filled value; a different value is reported to us as a conflict).",
        "5. Export: with the project open, Script editor > export_annotations.groovy > Run (NOT 'Run for project').",
        f"   It writes {proj}/{stem}/annotations_geojson/ (one .geojson per region + export_summary.csv).",
        "   Read the warnings at the end (e.g. an annotation without a class), fix, save, export again.",
        f"6. Zip the project folder {proj}/{stem} (right-click > Send to > Compressed (zipped) folder).",
        "   The images are not in it, so the zip stays small.",
        f"7. Upload to upload/ (next to this download/ folder): the .geojson files, export_summary.csv,",
        f"   {tag}_metadata.csv and the zip.",
        "8. Tell us that you uploaded: we copy upload/ to permanent storage right away.",
        "Steps 4-8 can be repeated after every session; a new upload replaces the files of the same name, and the",
        "copy on permanent storage keeps the earlier versions.",
        "",
        f"Images: {n_channels} channels, named after this slide's own qptiff, DAPI blue"
        + (", the other channels coloured by lineage." if colored else ", the other channels white (no colour table yet)."),
        "",
    ]


def readme(tag, stem, trial, off, tiles, notes, st, archive, project, annotator, n_channels, colored, dictionary=None, qp=None):
    g = 2 ** 30
    lines = [
        f"QuPath annotation {tag}  ({stem}), project {project}",
        f"Written {datetime.date.today().isoformat()} by tools/prepare_annotation_trial.py",
        "",
    ]
    if "/scratch/" in os.path.abspath(trial):
        lines += [f"!! This folder is on SCRATCH: files are PURGED after {PURGE_DAYS} days. Download what you need soon.",
                  "!! Uploads are copied to permanent storage (" + archive + ") by us right after each upload;",
                  "!! tell us when you upload.", ""]
    else:
        lines += ["Uploads are copied to permanent storage (" + archive + ") by us; tell us when you upload.", ""]
    if st["ome_bytes"]:
        lines += [f"Download size: {st['ome_bytes'] / g:.1f} GiB for the {st['done']} images "
                  f"(+ {st['other_bytes'] / 2**20:.1f} MiB other files). Status: {st['done']}/{st['n']} converted and verified.", ""]
    lines += what_to_do(tag, stem, project, annotator, n_channels, colored, dictionary, qp)
    lines += [
        "WHAT IS WHERE",
        "=============",
        "download/",
        f"  {stem}/   {len(off)} regions: <unique_region>.ome.tif ({n_channels} channels),",
        "             <unique_region>.json (slide offset, pixel size, channels; keep it next to the image),",
        "             <unique_region>.display.json (display ranges, set by create_projects.groovy)",
        f"  {tag}_region_map.png      region numbers on the slide (= the number in the image name, regNNN)",
        f"  {tag}_metadata.csv          one row per region: fill in the empty columns for the regions you annotate",
        "  qupath_classes.csv         annotation classes (CLASSES_FILE in create_projects.groovy)",
        "  create_projects.groovy     builds the QuPath project from your local copy of the images",
        "  export_annotations.groovy  writes one GeoJSON per region + export_summary.csv",
        "  apply_display_ranges.groovy  resets display ranges and colours (after images with new colours)",
        "  qupath_annotation_howto.md the how-to (classes, how to draw them)",
        "upload/",
        f"  put here: the GeoJSON files, export_summary.csv, {tag}_metadata.csv (filled in),",
        "            the zipped QuPath project folder (no images)",
        "",
        "Image name = unique_region = <slide>_regNNN; NNN is the region number on the region map.",
        "",
    ]
    if len(tiles):
        lines += ["Damaged tiles (unreadable in the qptiff; filled with 0 = black square in that one channel only):"]
        for _, t in tiles.iterrows():
            lines.append(f"  reg{t.region:03d}  channel {t.channel} (page {t.page}), region pixels x {t.region_x0}-{t.region_x1}, "
                         f"y {t.region_y0}-{t.region_y1}")
        lines += ["  Other channels there are fine. Do not read that patch as 'no signal' in that channel.", ""]
    else:
        lines += ["Damaged tiles: none logged.", ""]
    if dictionary:
        lines += ["METADATA COLUMNS (" + f"{tag}_metadata.csv" + ")", "================", dictionary.rstrip("\n"), ""]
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
    ap.add_argument("--tma", required=True, help="slide tag: the slide whose name contains _<tag>_, e.g. TMA5")
    ap.add_argument("--project", default=DEFAULT_PROJECT, help="projects/<project>/: qupath_classes.csv, channel_colors.csv")
    ap.add_argument("--annotator", default="", help="name for the README (e.g. Adrian)")
    ap.add_argument("--crops", required=True)
    ap.add_argument("--qptiff-dir", required=True, help="folder with <slide>.qptiff and <slide>_channelnames.txt")
    ap.add_argument("--trial", required=True, help="trial folder for this TMA, e.g. .../annotation_trial/TMA5")
    ap.add_argument("--archive", default="(archive folder on work)")
    ap.add_argument("--master", required=True, help="<root_path>/metadata.csv: the worksheet holds its rows of this slide")
    ap.add_argument("--settings", help="projects/<project>/settings.yaml: the qupath: section fills the folder lines of "
                                       "create_projects.groovy in download/")
    args = ap.parse_args()

    stem = find_slide(args.crops, args.tma)
    qp = qupath_settings(args.settings)
    classes_src = os.path.join(REPO, "projects", args.project, "qupath_classes.csv")
    if not os.path.isfile(classes_src):
        raise TrialError(f"no {classes_src}: the project needs its QuPath classes")
    colored = os.path.isfile(os.path.join(REPO, "projects", args.project, "channel_colors.csv"))
    off = check_crops(args.crops, stem)
    # channel names of this slide: its own <slide>_channelnames.txt (notebook 00), checked against the qptiff
    # (the page order differs between slides: TMA1/TMA2 vs TMA3-10)
    channels = chn.slide_channels(args.qptiff_dir, stem)
    if channels != ome.qptiff_biomarkers(os.path.join(args.qptiff_dir, f"{stem}.qptiff")):
        raise TrialError(f"{chn.slide_file(args.qptiff_dir, stem)} differs from the qptiff's names: write it again (notebook 00)")
    order_note = f"channel names from {os.path.basename(chn.slide_file(args.qptiff_dir, stem))} (= the qptiff)"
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
    dict_path = os.path.join(os.path.dirname(os.path.abspath(args.master)), mmt.DICTIONARY_NAME)
    dictionary = None
    if os.path.isfile(dict_path):
        with open(dict_path, encoding="utf-8") as f:
            dictionary = f.read()
        notes.append(f"column descriptions from {mmt.DICTIONARY_NAME} (in README.txt)")
    else:
        notes.append(f"no {mmt.DICTIONARY_NAME} next to the master (settings without a metadata section)")

    if args.action == "prepare":
        for d in (dl, up, lists, os.path.join(dl, stem)):
            os.makedirs(d, exist_ok=True)
        changed = [n for s, n in [(map_src, f"{args.tma}_region_map.png"), (classes_src, "qupath_classes.csv")]
                   + [(os.path.join(REPO, p), os.path.basename(p)) for p in SCRIPTS if not p.endswith("create_projects.groovy")]
                   if copy_if_changed(s, os.path.join(dl, n))]
        # create_projects.groovy with the folder lines from settings (qupath:), else as in the repository
        with open(os.path.join(REPO, "tools/qupath/create_projects.groovy"), encoding="utf-8") as f:
            groovy = fill_groovy(f.read(), qp, args.tma)
        gpath = os.path.join(dl, "create_projects.groovy")
        old = open(gpath, encoding="utf-8").read() if os.path.isfile(gpath) else None
        if old != groovy:
            with open(gpath + ".part", "w", encoding="utf-8") as f:
                f.write(groovy)
            os.replace(gpath + ".part", gpath)
            changed.append("create_projects.groovy")
        # worksheet: a copy of the slide's rows of the master
        meta_out = os.path.join(dl, f"{args.tma}_metadata.csv")
        sheet, sheet_note = mmt.worksheet(stem, os.path.join(args.crops, stem + mmt.OFFSETS_SUFFIX), args.master)
        mmt.write(sheet, meta_out + ".new", force=True)
        if copy_if_changed(meta_out + ".new", meta_out):
            changed.append(f"{args.tma}_metadata.csv")
        os.remove(meta_out + ".new")
        notes.append(f"{args.tma}_metadata.csv: {sheet_note}")
        old_tpl = os.path.join(dl, "metadata_template.csv")      # before 2026-12: the worksheet had this name
        if os.path.exists(old_tpl):
            old = mmt.read_sheet(old_tpl)[0]
            if any((old[c].str.strip() != "").any() for c in old.columns if c not in mmt.KEY_COLUMNS):
                print(f"WARNING: {old_tpl} has entries: kept; merge it by hand (tools/metadata_sheet.py merge)")
            else:
                os.remove(old_tpl)
                changed.append("metadata_template.csv removed (empty; replaced by the worksheet)")
        with open(os.path.join(lists, f"ome_{args.tma}.txt"), "w") as f:
            f.write("".join(r + "\n" for r in off["region"]))
        print(f"{stem}: {len(off)} regions; written/updated in download/: {changed or 'nothing'}")
        print(f"region list: {os.path.join(lists, f'ome_{args.tma}.txt')}")

    st = status(args.trial, stem, off)
    with open(os.path.join(dl, "README.txt"), "w") as f:
        f.write(readme(args.tma, stem, args.trial, off, tiles, notes, st, args.archive, args.project, args.annotator,
                       len(channels), colored, dictionary, qp))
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
    except (TrialError, mmt.SheetError) as e:
        sys.exit(f"ERROR: {e}")
