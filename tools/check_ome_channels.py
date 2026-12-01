#!/usr/bin/env python3
"""Compare the channel list of every OME-TIFF sidecar (<unique_region>.json) with its slide's channel file.

The OME-TIFFs carry channel names; they must be the names of the slide the pixels come from
(<slide>_channelnames.txt, notebook 00). Reads only. Prints one line per sidecar and a summary.

    python tools/check_ome_channels.py --ome-dir <folder with sidecars, searched recursively> --channels-dir <data_path>
Exit code 1 if any sidecar differs or its slide has no channel file.
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ome-dir", required=True)
    ap.add_argument("--channels-dir", required=True, help="folder with the <slide>_channelnames.txt files")
    args = ap.parse_args()
    sides = sorted(p for p in glob.glob(os.path.join(glob.escape(args.ome_dir), "**", "*.json"), recursive=True)
                   if not p.endswith(".display.json") and os.path.isfile(p[:-5] + ".ome.tif"))
    if not sides:
        sys.exit(f"ERROR: no <unique_region>.json next to an .ome.tif under {args.ome_dir}")
    ok = bad = 0
    for p in sides:
        meta = json.load(open(p))
        region = meta.get("unique_region") or os.path.basename(p)[:-5]
        names = meta.get("channels") or []
        if names and isinstance(names[0], dict):
            names = [c.get("name") for c in names]
        try:
            ref = channels.region_channels(args.channels_dir, region)
        except channels.ChannelNameError as e:
            print(f"NO FILE   {region}: {str(e).splitlines()[0]}")
            bad += 1
            continue
        if names == ref:
            ok += 1
            print(f"OK        {region}: {len(names)} channels")
        else:
            diff = [i for i, (a, b) in enumerate(zip(names, ref)) if a != b]
            first = diff[0] if diff else min(len(names), len(ref))
            print(f"MISMATCH  {region}: {len(names)} vs {len(ref)} channels; first difference at page {first}: "
                  f"sidecar {names[first] if first < len(names) else '-'!r}, slide file {ref[first] if first < len(ref) else '-'!r}"
                  f" ({len(diff)} pages differ)")
            bad += 1
    print(f"== {len(sides)} sidecars: {ok} match their slide's channel file, {bad} do not")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
