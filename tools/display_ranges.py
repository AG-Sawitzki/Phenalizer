#!/usr/bin/env python3
"""Display ranges for QuPath: per region and channel the (low, high) percentile of the pixels.

Writes <ome-dir>/<unique_region>.display.json next to each <unique_region>.ome.tif. Display only: images
and sidecars are not changed. tools/qupath/create_projects.groovy applies the file to images it adds;
tools/qupath/apply_display_ranges.groovy applies it to images already in a project.

Pixels are read from the crops if --crops is given (<crops>/<unique_region>.tif, faster on local disk),
else from the OME-TIFF (level 0). Channel names come from the OME sidecar (<unique_region>.json).

    python tools/display_ranges.py --ome-dir C:/.../ome_itcaim --crops crops            # 10th / 99.95th
    python tools/display_ranges.py --ome-dir ... --low 5 --high 99.9 --overwrite
"""
import argparse
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import ome  # noqa: E402


def one(job):
    region, src, names, out_dir, low, high, step = job
    r = ome.channel_display_ranges(src, names=names, low=low, high=high, step=step)
    return ome.write_display_ranges(out_dir, region, r), r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ome-dir", required=True, help="folder with <unique_region>.ome.tif + .json (also in subfolders)")
    ap.add_argument("--crops", help="folder with the source crops <unique_region>.tif (read instead of the OME-TIFF)")
    ap.add_argument("--low", type=float, default=ome.DISPLAY_LOW_PERCENTILE, help="lower percentile (default %(default)s)")
    ap.add_argument("--high", type=float, default=ome.DISPLAY_HIGH_PERCENTILE, help="upper percentile (default %(default)s)")
    ap.add_argument("--step", type=int, default=1, help="read every step-th row/column (default 1 = all pixels)")
    ap.add_argument("--regions", nargs="*", help="only these regions")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    if not 0 <= a.low < a.high <= 100:
        sys.exit("ERROR: need 0 <= --low < --high <= 100")

    jobs = []
    for f in sorted(glob.glob(os.path.join(glob.escape(a.ome_dir), "**", "*" + ome.OME_SUFFIX), recursive=True)):
        region = os.path.basename(f)[:-len(ome.OME_SUFFIX)]
        if a.regions and region not in a.regions:
            continue
        out_dir = os.path.dirname(f)
        if os.path.exists(ome.display_path(out_dir, region)) and not a.overwrite:
            print(f"{region}: display ranges exist (use --overwrite)")
            continue
        side = os.path.join(out_dir, region + ".json")
        names = json.load(open(side)).get("channels") if os.path.exists(side) else None
        if names and isinstance(names[0], dict):
            names = [c.get("name") for c in names]
        src = os.path.join(a.crops, region + ".tif") if a.crops else f
        if not os.path.exists(src):
            sys.exit(f"ERROR: {src} not found")
        jobs.append((region, src, names, out_dir, a.low, a.high, a.step))
    if not jobs:
        print("nothing to do")
        return
    with ProcessPoolExecutor(a.workers) as ex:
        for path, r in ex.map(one, jobs):
            dapi = r["channels"][0]
            print(f"{os.path.basename(path)}: {len(r['channels'])} channels; {dapi['name']} {dapi['min']:.0f}-{dapi['max']:.0f}")


if __name__ == "__main__":
    main()
