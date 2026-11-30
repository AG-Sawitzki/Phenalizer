#!/usr/bin/env python3
"""Compare the channel order of every qptiff with channelnames.txt. Reads only.

The pipeline names page k of every slide's region TIFFs after line k of channelnames.txt. That holds only if
every qptiff has its pages in the same order. This prints, per qptiff, whether its <Biomarker> list (the
instrument's own name for each full-resolution page) equals channelnames.txt, and if not, every page that
differs, with the filter of that page and the filter the marker has on the reference slide (the first qptiff
that matches channelnames.txt). A marker's reporter filter is fixed, so a page whose filter does not fit the
name in channelnames.txt cannot be that marker.

    python tools/check_channel_order.py --qptiff-dir <folder with *.qptiff and channelnames.txt> [--csv out.csv]
Exit code 1 if any qptiff differs.
"""
import argparse
import glob
import os
import sys
import xml.etree.ElementTree as ET

import pandas as pd


def page_meta(path):
    import tifffile
    out = []
    with tifffile.TiffFile(path) as tif:
        for i, page in enumerate(tif.series[0].pages):
            r = ET.fromstring(page.description)
            out.append(dict(page=i, biomarker=(r.findtext("Biomarker") or "").strip(),
                            filter=(r.findtext("Name") or "").strip(), exposure=r.findtext("ExposureTime")))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qptiff-dir", required=True)
    ap.add_argument("--csv", help="write the differing pages of all slides to this csv")
    args = ap.parse_args()
    txt = [l.strip() for l in open(os.path.join(args.qptiff_dir, "channelnames.txt")) if l.strip()]
    paths = sorted(glob.glob(os.path.join(glob.escape(args.qptiff_dir), "*.qptiff")))
    metas = {os.path.basename(p): page_meta(p) for p in paths}
    ref = next((m for m in metas.values() if [r["biomarker"] for r in m] == txt), None)
    ref_filter = {r["biomarker"]: r["filter"] for r in ref} if ref else {}
    rows, bad = [], 0
    for name, meta in metas.items():
        bio = [r["biomarker"] for r in meta]
        if bio == txt:
            print(f"OK       {name}: {len(bio)} pages, same order as channelnames.txt")
            continue
        bad += 1
        same_set = sorted(bio) == sorted(txt)
        diff = [r for r, t in zip(meta, txt) if r["biomarker"] != t]
        print(f"DIFFERS  {name}: {len(bio)} pages (channelnames.txt {len(txt)}), same markers: {same_set}, "
              f"{len(diff)} pages differ (pages {diff[0]['page']}-{diff[-1]['page']})" if diff else
              f"DIFFERS  {name}: {len(bio)} pages, channelnames.txt {len(txt)}")
        for r in diff:
            t = txt[r["page"]] if r["page"] < len(txt) else ""
            fit = ref_filter.get(t)
            print(f"   page {r['page']:3d}: channelnames.txt {t:18s} qptiff {r['biomarker']:18s} filter {r['filter']:9s}"
                  + (f" ({t} uses {fit} on the reference slide{'' if fit == r['filter'] else ': cannot be ' + t})" if fit else ""))
            rows.append(dict(qptiff=name, page=r["page"], channelnames_txt=t, qptiff_biomarker=r["biomarker"],
                             filter=r["filter"], txt_marker_filter_on_reference=fit))
    if args.csv:
        pd.DataFrame(rows).to_csv(args.csv, index=False)
        print(f"differing pages -> {args.csv}")
    print(f"== {len(metas)} qptiffs, {bad} differ from channelnames.txt" + ("" if ref else "; no qptiff matches channelnames.txt"))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
