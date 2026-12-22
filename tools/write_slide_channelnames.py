#!/usr/bin/env python3
"""Write one <slide>_channelnames.txt per qptiff (the page order of that slide), next to the qptiffs.

Same as the per-slide cell of notebook 00 (phenalizer.channels), without a config file. Prints which slides
share a page order.
An existing file with other content is kept as <name>.before_<date-time> before it is replaced.
With --colors, the project's colour table (projects/<name>/channel_colors.csv) is written too if it does not
exist: every marker of the slides with a starter colour (DAPI blue, groups empty), to adjust by hand later. An
existing table only gets the markers it lacks; no line in it is changed.

    python tools/write_slide_channelnames.py --qptiff-dir /data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
    python tools/write_slide_channelnames.py --qptiff-dir $Q --colors projects/$P/channel_colors.csv
Exit code 1 if the slides do not all have the same page order (the files are written anyway).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels, ome  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qptiff-dir", required=True)
    ap.add_argument("--out-dir", help="write the files here instead of next to the qptiffs")
    ap.add_argument("--colors", help="the project's colour table, e.g. projects/<name>/channel_colors.csv: written "
                                     "if missing, topped up with new markers, never changed otherwise")
    args = ap.parse_args()
    df = channels.write_all_slide_channelnames(args.qptiff_dir, args.out_dir)
    print(df[["order", "n_channels", "same_markers", "status", "slide"]].to_string(index=False))
    if args.colors:
        names = [n for f in df["file"] for n in channels.read_slide_channelnames(f)]
        created, added = ome.ensure_channel_colors(args.colors, names)
        if created:
            print(f"colour table written: {args.colors} ({len(added)} markers, starter colours; adjust by hand, then commit)")
        elif added:
            print(f"colour table {args.colors}: added {len(added)} new markers {added} (commit it)")
        else:
            print(f"colour table {args.colors}: every marker listed already, nothing changed")
    n_orders = df["order"].nunique()
    print(f"== {len(df)} slides, {n_orders} page order(s)")
    if not df["same_markers"].all():
        print("WARNING: not every slide has the same set of markers")
    sys.exit(0 if n_orders == 1 and df["same_markers"].all() else 1)


if __name__ == "__main__":
    main()
