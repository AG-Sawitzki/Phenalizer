#!/usr/bin/env python3
"""Audit: were the feature tables of earlier runs named with the right channel order? Reads only (headers).

For every ``*_features.csv`` under the given roots: the channel columns (in table order) are compared with the
true page order of the table's slide (``<slide>_channelnames.txt`` in --channels-dir, notebook 00). One line per
run folder (the folder above 02_segmentation) and slide:

    correct      the columns are the slide's own names in page order
    MISLABELLED  same markers, other order: page k was named after another slide's list (which one, if it is
                 the order of another slide: e.g. the D: copy = TMA1/TMA2 order)
    other        not the slide's markers (another panel, or a slide without channel file)

    python tools/audit_feature_order.py --channels-dir <qptiff dir with *_channelnames.txt> --roots <dir> [<dir> ...]
"""
import argparse
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels  # noqa: E402


def find_tables(roots):
    for root in roots:
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if not d.startswith(".")]
            for f in filenames:
                if f.endswith("_features.csv"):
                    yield os.path.join(dirpath, f)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--channels-dir", required=True)
    ap.add_argument("--roots", nargs="+", required=True)
    args = ap.parse_args()
    slide_lists = {}
    for f in os.listdir(args.channels_dir):
        if f.endswith(channels.SUFFIX):
            slide_lists[f[: -len(channels.SUFFIX)]] = channels.read_slide_channelnames(os.path.join(args.channels_dir, f))
    orders = {tuple(v): k for k, v in sorted(slide_lists.items(), reverse=True)}   # order -> a slide that has it
    result = collections.OrderedDict()
    for path in find_tables(args.roots):
        try:
            slide = channels.region_slide(path)
        except channels.ChannelNameError:
            continue
        run = os.path.dirname(path)
        if os.path.basename(run) == "02_segmentation":
            run = os.path.dirname(run)
        with open(path, newline="") as fh:
            header = next(csv.reader(fh), [])
        truth = slide_lists.get(slide)
        if truth is None:
            status = "other (no channel file for this slide)"
        else:
            present = [c for c in header if c in set(truth)]
            if present == truth:
                status = "correct"
            elif sorted(present) == sorted(truth):
                like = orders.get(tuple(present))
                status = "MISLABELLED" + (f" (named in the order of {like})" if like else "")
            else:
                status = f"other ({len(present)} of {len(truth)} channels)"
        result.setdefault((run, slide), collections.Counter())[status] += 1
    if not result:
        sys.exit("no *_features.csv with a <slide>_regNNN name under the roots")
    bad = 0
    for (run, slide), c in result.items():
        for status, n in c.items():
            bad += status.startswith("MISLABELLED") * n
            print(f"{status:12s} {n:4d} tables  {slide}  in {run}")
    print(f"== {sum(sum(c.values()) for c in result.values())} feature tables, {bad} mislabelled")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
