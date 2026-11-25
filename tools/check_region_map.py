#!/usr/bin/env python3
"""Find where each region TIFF sits on its qptiff, and flag suspicious regions. Reads only.

Region TIFFs (from notebook 01) carry no coordinates. This tool finds them on the slide by template
matching on the 16x pyramid level (DAPI), so that results can be put back into the qptiff (QuPath).

Usage
-----
    python tools/check_region_map.py <qptiff> <region folder> --out <dir> [--pattern TEXT] [--level-factor 16]

Writes to --out:
    region_offsets.csv     region, x, y, w, h (full-resolution slide px), score, n_blobs, overlaps, flags
    region_map.png         the 16x slide (DAPI, log) with every region box and number; flagged boxes in red

Flags:
    low_score   template score < 0.9 (region not found reliably)
    overlap     box overlaps another region's box
    large       width, height or area > 1.5 x the median
    multi_blob  more than one tissue blob inside the box (possibly two cores extracted as one region)

The region name is the TIFF file name without .tif, as in tools/eosinophil_scan.py (--offsets).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi


def read_level(qptiff, factor):
    """Page 0 (DAPI) of the pyramid level closest to ``factor``x; returns image and (fy, fx) scale."""
    import tifffile

    with tifffile.TiffFile(qptiff) as tf:
        s = tf.series[0]
        H, W = s.levels[0].shape[-2:]
        best = min(s.levels, key=lambda lv: abs(W / lv.shape[-1] - factor))
        img = best.pages[0].asarray()
    return img, (H / img.shape[0], W / img.shape[1]), (H, W)


def bin_image(a, f):
    h, w = a.shape[0] // f, a.shape[1] // f
    return a[: h * f, : w * f].astype(np.float32).reshape(h, f, w, f).mean((1, 3))


def blob_mask(log_img):
    from skimage.filters import threshold_otsu

    x = ndi.gaussian_filter(log_img, 2)
    m = x > threshold_otsu(x)
    return ndi.binary_fill_holes(ndi.binary_closing(m, iterations=2))


def main():
    import tifffile
    from skimage.feature import match_template

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("qptiff")
    ap.add_argument("regions")
    ap.add_argument("--out", required=True)
    ap.add_argument("--pattern", default="", help="only region TIFFs whose name contains this text")
    ap.add_argument("--level-factor", type=int, default=16)
    ap.add_argument("--min-score", type=float, default=0.9)
    ap.add_argument("--blob-frac", type=float, default=0.05,
                    help="a tissue blob counts if it covers at least this share of the box")
    a = ap.parse_args()

    tifs = sorted(p for p in Path(a.regions).glob("*.tif") if a.pattern in p.name)
    if not tifs:
        sys.exit(f"no *.tif with {a.pattern!r} in {a.regions}")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    slide, (fy, fx), (H, W) = read_level(a.qptiff, a.level_factor)
    f = int(round(fx))
    slide_log = np.log1p(slide.astype(np.float32))
    slide_blobs = blob_mask(slide_log)
    print(f"slide {W} x {H}, level {slide.shape[1]} x {slide.shape[0]} (factor {fx:.2f} / {fy:.2f})")

    rows = []
    for tif in tifs:
        dapi = tifffile.memmap(str(tif), page=0, mode="r")
        h_full, w_full = dapi.shape
        tmpl = np.log1p(bin_image(np.asarray(dapi), f))
        res = match_template(slide_log, tmpl)
        iy, ix = np.unravel_index(np.argmax(res), res.shape)
        score = float(res[iy, ix])
        x, y = int(round(ix * fx)), int(round(iy * fy))
        box = slide_blobs[iy: iy + tmpl.shape[0], ix: ix + tmpl.shape[1]]
        lab, n = ndi.label(box)
        sizes = ndi.sum(box, lab, range(1, n + 1)) if n else np.array([])
        n_blobs = int((sizes >= a.blob_frac * box.size).sum())
        m = re.search(r"reg\d+", tif.stem)
        rows.append(dict(region=tif.stem, reg=m.group(0) if m else tif.stem, x=x, y=y, w=w_full, h=h_full,
                         score=round(score, 3), n_blobs=n_blobs))
        print(f"  {rows[-1]['reg']}: x={x} y={y} w={w_full} h={h_full} score={score:.3f} blobs={n_blobs}", flush=True)

    df = pd.DataFrame(rows)
    med_w, med_h, med_a = df.w.median(), df.h.median(), (df.w * df.h).median()
    overlaps = []
    for i, r in df.iterrows():
        o = [q.reg for j, q in df.iterrows() if j != i and r.x < q.x + q.w and q.x < r.x + r.w
             and r.y < q.y + q.h and q.y < r.y + r.h]
        overlaps.append(" ".join(o))
    df["overlaps"] = overlaps
    flags = []
    for r in df.itertuples():
        fl = []
        if r.score < a.min_score:
            fl.append("low_score")
        if r.overlaps:
            fl.append("overlap")
        if r.w > 1.5 * med_w or r.h > 1.5 * med_h or r.w * r.h > 1.5 * med_a:
            fl.append("large")
        if r.n_blobs > 1:
            fl.append("multi_blob")
        flags.append(" ".join(fl))
    df["flags"] = flags
    df.drop(columns="reg").to_csv(out / "region_offsets.csv", index=False)

    from PIL import Image, ImageDraw, ImageFont
    try:
        F = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 28)
        Fs = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22)
    except OSError:
        F, Fs = ImageFont.load_default(size=28), ImageFont.load_default(size=22)
    lo, hi = np.percentile(slide_log, [1, 99.8])
    g = (255 * np.clip((slide_log - lo) / (hi - lo + 1e-9), 0, 1)).astype(np.uint8)
    im = Image.fromarray(g).convert("RGB")
    d = ImageDraw.Draw(im)
    for r in df.itertuples():
        col = (255, 60, 60) if r.flags else (0, 220, 255)
        x0, y0 = r.x / fx, r.y / fy
        d.rectangle([x0, y0, x0 + r.w / fx, y0 + r.h / fy], outline=col, width=3)
        d.text((x0 + 8, y0 + 6), r.reg.replace("reg", ""), fill=col, font=F)
        if r.flags:
            d.text((x0 + 8, y0 + 38), r.flags, fill=col, font=Fs)
    cv = Image.new("RGB", (im.width, im.height + 50), "white")
    cv.paste(im, (0, 50))
    ImageDraw.Draw(cv).text((10, 12), f"{Path(a.qptiff).name}: {len(df)} regions; red = flagged "
                            f"({int((df['flags'] != '').sum())})", fill=(0, 55, 84), font=Fs)
    cv.save(out / "region_map.png")
    print(df[df["flags"] != ""].drop(columns="region").to_string(index=False) if (df["flags"] != "").any() else "no flags")


if __name__ == "__main__":
    main()
