#!/usr/bin/env python3
"""Convert region crops (01_tissue_extract/<slide>_regNNN.tif) to pyramidal OME-TIFFs for QuPath / Fiji.

Output: ``<out-root>/<slide>/<unique_region>.ome.tif`` + ``<unique_region>.json`` (sidecar: slide offset,
pixel size, channels, source, verification). The crops are only read. See phenalizer/ome.py.

Per slide the tool needs, in ``--qptiff-dir``: ``<slide>.qptiff`` (pixel size, biomarker names) and
``<slide>_channelnames.txt`` (notebook 00, phenalizer.channels); in ``--crops``: ``<slide>_region_offsets.csv`` (extractor v2, region_map: true).

Select regions (union of the options; names are unique_region = crop file name without .tif):
    --regions NAME [NAME ...]   --region-list FILE (one per line, # comments)   --slide STEM [STEM ...]

Then one of:
    (default)            convert every selected region that is not done yet
    --task-id N          convert only the N-th selected region (1-based; SLURM: --task-id $SLURM_ARRAY_TASK_ID)
    --write-list FILE    write the selected regions to FILE (with --todo: only those not done), no conversion
    --estimate           sizes of the selected crops, projected output size (ratio of the regions done so far)

A region is done when its .ome.tif and .json exist and the sidecar says verified; done regions are skipped
(``--force`` converts again). Each conversion also writes ``<unique_region>.display.json`` (QuPath display
range per channel, 10th / 99.95th percentile; tools/display_ranges.py for other percentiles); a done region
without one gets it on the next run (``--no-display-ranges``: off). Examples:

    python tools/region_to_ome.py --crops $C --qptiff-dir $Q --out-root $O --regions <slide>_reg011
    python tools/region_to_ome.py --crops $C --qptiff-dir $Q --out-root $O --slide <slide> --estimate
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels, ome  # noqa: E402


def selected_regions(args):
    names = list(args.regions or [])
    for path in args.region_list or []:
        with open(path) as f:
            names += [ln.split("#")[0].strip() for ln in f if ln.split("#")[0].strip()]
    for stem in args.slide or []:
        found = sorted(glob.glob(os.path.join(glob.escape(args.crops), f"{glob.escape(stem)}_reg[0-9]*.tif")))
        if not found:
            sys.exit(f"ERROR: no crops {stem}_regNNN.tif in {args.crops}")
        names += [os.path.splitext(os.path.basename(p))[0] for p in found]
    seen, out = set(), []
    for n in names:
        n = n[:-4] if n.endswith(".tif") else n
        if n not in seen:
            seen.add(n)
            out.append(n)
    if not out:
        sys.exit("ERROR: no regions selected (--regions, --region-list or --slide)")
    return out


def out_dir(args, region):
    return os.path.join(args.out_root, ome.region_slide_stem(region))


_colors = {}


def colors_table(args):
    if args.colors and "t" not in _colors:
        _colors["t"] = ome.read_channel_colors(args.colors)
    return _colors.get("t")


def display_ranges(args, region, src, odir):
    """<unique_region>.display.json (QuPath display range per channel, see tools/display_ranges.py) from the crop."""
    if args.no_display_ranges:
        return
    with open(ome.ome_paths(odir, region)[1]) as f:
        names = json.load(f).get("channels")
    if names and isinstance(names[0], dict):
        names = [c.get("name") for c in names]
    r = ome.channel_display_ranges(src, names=names)
    ome.write_display_ranges(odir, region, r)
    print(f"{region}: display ranges ({r['low_percentile']:g}th / {r['high_percentile']:g}th percentile) written")


def convert(args, region):
    stem = ome.region_slide_stem(region)
    src = os.path.join(args.crops, region + ".tif")
    odir = out_dir(args, region)
    if ome.is_done(odir, region) and not args.force:
        if not args.no_display_ranges and not os.path.exists(ome.display_path(odir, region)):
            display_ranges(args, region, src, odir)       # converted before display ranges existed
            print(f"{region}: done, skipped (display ranges added)")
        else:
            print(f"{region}: done, skipped")
        return "skipped"
    # not done (or --force): convert_region writes .part files and replaces .ome.tif / .json only at the end
    offsets = args.offsets or os.path.join(args.crops, f"{stem}_region_offsets.csv")
    ome.convert_region(
        src, odir,
        qptiff_path=os.path.join(args.qptiff_dir, f"{stem}.qptiff"),
        channelnames_path=channels.slide_file(args.qptiff_dir, stem),   # this slide's own channel file
        offsets_csv=offsets if os.path.isfile(offsets) else None,
        names_source=args.names, colors_table=colors_table(args), maxworkers=args.workers, verify_pixels=not args.no_verify,
        overwrite=True)
    if not os.path.isfile(offsets):
        print(f"WARNING: {offsets} missing: no slide offset in the metadata")
    display_ranges(args, region, src, odir)
    return "converted"


def estimate(args, regions):
    src_total, done_src, done_out, missing = 0, 0, 0, []
    for r in regions:
        src = os.path.join(args.crops, r + ".tif")
        if not os.path.isfile(src):
            missing.append(r)
            continue
        size = os.path.getsize(src)
        src_total += size
        if ome.is_done(out_dir(args, r), r):
            with open(ome.ome_paths(out_dir(args, r), r)[1]) as f:
                done_src += size
                done_out += json.load(f)["ome_bytes"]
    ratio = done_out / done_src if done_src else args.ratio
    src_ratio = "measured on the regions done" if done_src else "assumed (--ratio), nothing done yet"
    free = os.statvfs(args.out_root if os.path.isdir(args.out_root) else os.path.dirname(os.path.abspath(args.out_root)))
    g = 2 ** 30
    print(f"{len(regions)} regions, crops {src_total / g:.1f} GiB; ratio {ratio:.3f} ({src_ratio})")
    print(f"projected output {src_total * ratio / g:.1f} GiB, of which done {done_out / g:.1f} GiB; "
          f"still to write ~{(src_total - done_src) * ratio / g:.1f} GiB; free there {free.f_bavail * free.f_frsize / g:.1f} GiB")
    if missing:
        print(f"WARNING: {len(missing)} selected regions have no crop: {missing[:5]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crops", required=True, help="folder with <slide>_regNNN.tif and <slide>_region_offsets.csv")
    ap.add_argument("--qptiff-dir", required=True, help="folder with <slide>.qptiff and <slide>_channelnames.txt")
    ap.add_argument("--out-root", required=True, help="output root; files go to <out-root>/<slide>/")
    ap.add_argument("--colors", help="colour table (marker, color_rgb_hex), e.g. projects/TopGut_PCF_analysis/channel_colors.csv; "
                    "without it every channel is white except DAPI (blue)")
    ap.add_argument("--offsets", help="region offsets csv (default: <crops>/<slide>_region_offsets.csv)")
    ap.add_argument("--regions", nargs="+")
    ap.add_argument("--region-list", action="append")
    ap.add_argument("--slide", nargs="+")
    ap.add_argument("--task-id", type=int)
    ap.add_argument("--write-list")
    ap.add_argument("--todo", action="store_true", help="with --write-list: only regions not done")
    ap.add_argument("--estimate", action="store_true")
    ap.add_argument("--ratio", type=float, default=0.65, help="output/crop size ratio for --estimate before any region is done")
    ap.add_argument("--names", choices=("check", "txt", "qptiff"), default="check",
                    help="channel names: check (default) = the slide's <slide>_channelnames.txt, checked against the "
                         "qptiff's <Biomarker> per page; txt = that file only; qptiff = the qptiff only")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) or None)
    ap.add_argument("--force", action="store_true", help="convert again even if done")
    ap.add_argument("--no-verify", action="store_true", help="skip the pixel comparison with the crop")
    ap.add_argument("--no-display-ranges", action="store_true",
                    help="do not write <unique_region>.display.json (QuPath display ranges, 10th / 99.95th percentile "
                         "per channel; also added to regions already done that have none)")
    args = ap.parse_args()

    if os.path.realpath(args.out_root) == os.path.realpath(args.crops):
        sys.exit("ERROR: --out-root is the crop folder; the crops are never written over")
    regions = selected_regions(args)

    if args.write_list:
        sel = [r for r in regions if not (args.todo and ome.is_done(out_dir(args, r), r))]
        with open(args.write_list, "w") as f:
            f.write("".join(r + "\n" for r in sel))
        print(f"{len(sel)} regions -> {args.write_list}")
        return
    if args.estimate:
        estimate(args, regions)
        return
    if args.task_id is not None:
        if not 1 <= args.task_id <= len(regions):
            sys.exit(f"ERROR: task id {args.task_id}, but {len(regions)} regions selected")
        regions = [regions[args.task_id - 1]]

    results, failed = {}, []
    for r in regions:
        try:
            results[r] = convert(args, r)
        except Exception as e:  # report and go on with the next region
            failed.append(r)
            print(f"ERROR {r}: {type(e).__name__}: {e}")
    print(f"== {sum(v == 'converted' for v in results.values())} converted, "
          f"{sum(v == 'skipped' for v in results.values())} skipped, {len(failed)} failed {failed or ''}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
