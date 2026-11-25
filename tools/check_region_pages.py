#!/usr/bin/env python3
"""Check pages (channels) of region TIFFs for zeros. Reads only.

The old extractor (reader: page) fills a whole page with 0 in every region when the page cannot be
decoded (TMA5 page 91: one corrupt tile). This tool shows, per region and page, the max, the mean and
the share of 0 pixels, and flags pages that are entirely 0.

Usage
-----
    python tools/check_region_pages.py <region TIFFs...> --pages 91 [90 92] [--out pages.csv]

Pages are 0-based (page 0 = DAPI). Put a neighbouring page next to the suspect one for comparison.
Exit code 1 if any checked page is entirely 0.
"""
import argparse
import csv
import os
import sys

import numpy as np


def main():
    import tifffile

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tifs", nargs="+")
    ap.add_argument("--pages", type=int, nargs="+", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    rows = []
    for f in sorted(a.tifs):
        with tifffile.TiffFile(f) as t:
            for pg in a.pages:
                if pg >= len(t.pages):
                    rows.append(dict(region=os.path.basename(f), page=pg, max="", mean="", zero_frac="",
                                     flag=f"missing (file has {len(t.pages)} pages)"))
                    continue
                x = t.pages[pg].asarray()
                mx = int(x.max())
                rows.append(dict(region=os.path.basename(f), page=pg, max=mx, mean=round(float(x.mean()), 2),
                                 zero_frac=round(float((x == 0).mean()), 4), flag="ALL_ZERO" if mx == 0 else ""))
        r = [q for q in rows if q["region"] == os.path.basename(f)]
        print(os.path.basename(f), " | ".join(f"p{q['page']}: max {q['max']} zero {q['zero_frac']} {q['flag']}"
                                              for q in r), flush=True)
    n_zero = sum(q["flag"] == "ALL_ZERO" for q in rows)
    print(f"{len(a.tifs)} regions, {len(a.pages)} page(s) each: {n_zero} page(s) entirely 0")
    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["region", "page", "max", "mean", "zero_frac", "flag"])
            w.writeheader()
            w.writerows(rows)
    return 1 if n_zero else 0


if __name__ == "__main__":
    sys.exit(main())
