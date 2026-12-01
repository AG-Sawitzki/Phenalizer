#!/usr/bin/env python3
"""Do the feature columns of a segmented region carry the right channel? Reads only.

For each region and marker: the page of that marker on the region's slide (<slide>_channelnames.txt), its mean
over each cell's Mesmer mask (seg_output_<region>.pickle), compared with the feature column of that name. A
correct table agrees to rounding (< 1e-6). Also prints the correlation with the page the marker would be on with
another slide's order, if that differs (what a wrongly named table would have read).

    python tools/check_feature_pages.py --seg-dir <02_segmentation> --pickle-dir <04_Mesmer_segmentation_results> \\
        --crops <01_tissue_extract> --channels-dir <qptiff dir> --markers Caveolin CD161 CD68 [--regions <unique_region> ...]
Exit code 1 if any marker disagrees.
"""
import argparse
import glob
import os
import pickle
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import channels  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seg-dir", required=True)
    ap.add_argument("--pickle-dir", required=True)
    ap.add_argument("--crops", required=True)
    ap.add_argument("--channels-dir", required=True)
    ap.add_argument("--markers", nargs="+", required=True)
    ap.add_argument("--regions", nargs="+")
    ap.add_argument("--tol", type=float, default=1e-6)
    args = ap.parse_args()
    import tifffile

    tables = sorted(glob.glob(os.path.join(glob.escape(args.seg_dir), "*_features.csv")))
    regions = [os.path.basename(t)[: -len("_features.csv")] for t in tables]
    if args.regions:
        regions = [r for r in regions if r in args.regions]
        lost = sorted(set(args.regions) - set(regions))
        if lost:
            sys.exit(f"ERROR: no feature table for {lost} in {args.seg_dir}")
    other_orders = {}
    for f in glob.glob(os.path.join(glob.escape(args.channels_dir), "*" + channels.SUFFIX)):
        names = channels.read_slide_channelnames(f)
        other_orders.setdefault(tuple(names), os.path.basename(f)[: -len(channels.SUFFIX)])
    bad = 0
    for region in regions:
        names = channels.region_channels(args.channels_dir, region)
        feats = pd.read_csv(os.path.join(args.seg_dir, region + "_features.csv"))
        with open(os.path.join(args.pickle_dir, f"seg_output_{region}.pickle"), "rb") as f:
            masks = np.asarray(pickle.load(f)["masks"]).squeeze()
        labels = feats["label"].to_numpy().astype(int)
        counts = np.bincount(masks.ravel(), minlength=labels.max() + 1)
        tif = os.path.join(args.crops, region + ".tif")
        print(f"{region}: {len(feats)} cells, slide file {os.path.basename(channels.region_channels_file(args.channels_dir, region))}")
        for marker in args.markers:
            page = channels.pages_of(names, [marker], region)[0]
            img = tifffile.imread(tif, key=page).astype(np.float64)
            mean = np.bincount(masks.ravel(), weights=img.ravel(), minlength=labels.max() + 1)[labels] / counts[labels]
            diff = float(np.max(np.abs(mean - feats[marker].to_numpy())))
            ok = diff < args.tol
            bad += not ok
            wrong = [(s, o.index(marker)) for o, s in other_orders.items() if marker in o and o.index(marker) != page]
            extra = ""
            if wrong:
                s, p = wrong[0]
                wimg = tifffile.imread(tif, key=p).astype(np.float64)
                wmean = np.bincount(masks.ravel(), weights=wimg.ravel(), minlength=labels.max() + 1)[labels] / counts[labels]
                extra = (f"; with {s}'s order it would be page {p} ({names[p]}), r = "
                         f"{np.corrcoef(wmean, feats[marker])[0, 1]:.2f}")
            print(f"  {'OK      ' if ok else 'MISMATCH'} {marker:12s} page {page:3d}: max |feature - page mean| = {diff:.2e}{extra}")
    print(f"== {len(regions)} regions x {len(args.markers)} markers: {bad} mismatches")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
