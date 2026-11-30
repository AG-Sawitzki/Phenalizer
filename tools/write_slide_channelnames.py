#!/usr/bin/env python3
"""Write one <slide>_channelnames.txt per qptiff (the page order of that slide), next to the qptiffs.

Same as the per-slide cell of notebook 00 (phenalizer.channels), without a config file. Prints which slides
share a page order and how each compares with the single channelnames.txt in the folder (if present).
An existing file with other content is kept as <name>.before_<date-time> before it is replaced.

    python tools/write_slide_channelnames.py --qptiff-dir /data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
Exit code 1 if the slides do not all have the same page order (the files are written anyway).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qptiff-dir", required=True)
    ap.add_argument("--out-dir", help="write the files here instead of next to the qptiffs")
    args = ap.parse_args()
    ref_path = os.path.join(args.qptiff_dir, "channelnames.txt")
    ref = channels.read_slide_channelnames(ref_path) if os.path.isfile(ref_path) else None
    df = channels.write_all_slide_channelnames(args.qptiff_dir, args.out_dir, reference=ref)
    cols = ["order", "n_channels", "same_markers", "status", "slide"]
    if ref is not None:
        cols[3:3] = ["same_as_reference", "first_diff_page"]
    print(df[cols].to_string(index=False))
    n_orders = df["order"].nunique()
    print(f"== {len(df)} slides, {n_orders} page order(s)" + ("" if ref is None else
          f"; {int(df['same_as_reference'].sum())} match {ref_path}"))
    if not df["same_markers"].all():
        print("WARNING: not every slide has the same set of markers")
    sys.exit(0 if n_orders == 1 and df["same_markers"].all() else 1)


if __name__ == "__main__":
    main()
