#!/usr/bin/env python3
"""Compare a new extraction of one slide with an old one, region by region. Reads only.

Regions are matched by their slide position (x, y, w, h), because the numbering changed (old: y then x,
new: rows). New positions: ``<slide>_region_offsets.csv`` (extractor v2). Old positions: the offsets
written by tools/check_region_map.py (``region_offsets.csv``, region names ``<slide>_regNNN``).

For each matched pair the TIFF files are compared byte by byte; if they differ, page by page
(which pages differ, and the share of differing pixels).

``--old-padding P``: the old crops were cut with P px more on every side (e.g. TMA2, WSL run, padding 1).
Old boxes are then matched as (x+P, y+P, w-2P, h-2P), and the old pages are compared without their
P px border (pixels only; the files cannot be byte-identical).

Usage
-----
    python tools/compare_extractions.py --new-dir <dir> --new-offsets <csv> --old-dir <dir> --old-offsets <csv>
        [--old-padding P] [--out compare.csv]

Exit code 0 if every matched pair is identical, 1 otherwise.
"""
import argparse
import filecmp
import os
import sys

import numpy as np
import pandas as pd


def page_diff(a, b, old_pad=0):
    import tifffile

    rows = []
    with tifffile.TiffFile(a) as ta, tifffile.TiffFile(b) as tb:
        if len(ta.pages) != len(tb.pages):
            return f"page count {len(ta.pages)} vs {len(tb.pages)}"
        for i, (pa, pb) in enumerate(zip(ta.pages, tb.pages)):
            x, y = pa.asarray(), pb.asarray()
            if old_pad:
                y = y[old_pad:-old_pad, old_pad:-old_pad]
            if x.shape != y.shape:
                return f"page {i}: shape {x.shape} vs {y.shape} (old trimmed by {old_pad})"
            if not np.array_equal(x, y):
                rows.append(f"p{i}:{(x != y).mean():.4f} ({int((x != y).sum())} px)"
                            f"{' (new all 0)' if x.max() == 0 else ''}"
                            f"{' (old all 0)' if y.max() == 0 else ''}")
    return "pixels identical (file bytes differ)" if not rows else " ".join(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--new-dir", required=True)
    ap.add_argument("--new-offsets", required=True)
    ap.add_argument("--old-dir", required=True)
    ap.add_argument("--old-offsets", required=True)
    ap.add_argument("--old-padding", type=int, default=0)
    ap.add_argument("--out")
    a = ap.parse_args()
    new = pd.read_csv(a.new_offsets)
    old = pd.read_csv(a.old_offsets)
    key = ["x", "y", "w", "h"]
    old["old_region"] = old["region"]
    P = a.old_padding
    if P:
        old = old.assign(x=old.x + P, y=old.y + P, w=old.w - 2 * P, h=old.h - 2 * P)
    m = new.merge(old[key + ["old_region"]], on=key, how="outer", indicator="side")
    rows = []
    for r in m.itertuples():
        if r.side == "left_only":
            rows.append(dict(new_region=r.region, old_region="", result="new only (no old crop at this position)"))
            continue
        if r.side == "right_only":
            rows.append(dict(new_region="", old_region=r.old_region, result="old only (no new crop at this position)"))
            continue
        fa = os.path.join(a.new_dir, f"{r.region}.tif")
        fb = os.path.join(a.old_dir, f"{r.old_region}.tif")
        if not os.path.exists(fa) or not os.path.exists(fb):
            res = f"missing file: {fa if not os.path.exists(fa) else fb}"
        elif not P and filecmp.cmp(fa, fb, shallow=False):
            res = "identical"
        else:
            res = page_diff(fa, fb, P)
            if res == "pixels identical (file bytes differ)" and P:
                res = "identical"   # pixels inside the old border: all that can be compared
        rows.append(dict(new_region=r.region, old_region=r.old_region, result=res))
        print(f"{str(r.region)[-6:]} <- {str(r.old_region)[-6:]}: {res}", flush=True)
    df = pd.DataFrame(rows)
    for r in df[df.result.str.contains("only")].itertuples():
        print(f"{str(r.new_region)[-6:] or '-':>6} <- {str(r.old_region)[-6:] or '-':>6}: {r.result}")
    n_id = int((df.result == "identical").sum())
    print(f"{len(df)} positions: {n_id} identical, {len(df) - n_id} not identical / unmatched")
    if a.out:
        df.to_csv(a.out, index=False)
    return 0 if n_id == len(df) else 1


if __name__ == "__main__":
    sys.exit(main())
