"""Tissue extractor (notebook 01), version 2 helpers. Switched on per project in settings.yaml:

    tissue_extraction:
      reader: tiles          # page (default): decode whole pages; tiles: only the tiles inside each region
      numbering: rows        # y_then_x (default): old order; rows: left to right, top to bottom
      row_gap: 0.5           # rows: a new row starts where the centroid y jumps by > row_gap x median height
      region_map: true       # write <slide>_region_map.png and <slide>_region_offsets.csv

``reader: tiles`` reads only the tiles that a region box touches, tile by tile. A tile that cannot be decoded
(e.g. TMA5 page 91, tile 3247: ``IMCD_LZW_TABLE_TOO_SMALL``) is filled with 0 and logged; the rest of the
page is kept. With ``reader: page`` such a page is lost (all 0) in every region. Both readers give the same
pixels where nothing is broken.

``region_offsets.csv`` has the slide position of every region TIFF (full-resolution px) and is read by
tools/eosinophil_scan.py ``--offsets`` (GeoJSON in qptiff coordinates).
"""
import os

import numpy as np
import pandas as pd

NUMBERING = ("y_then_x", "rows")
READERS = ("page", "tiles")


class TileReader:
    """Crops of qptiff pages that decode only the tiles (or strips) inside the crop."""

    def __init__(self, tif):
        self.tif = tif            # an open tifffile.TiffFile

    def crop(self, page_idx, y0, y1, x0, x1, fill=0):
        """Return (crop, failed): failed = list of dicts for tiles that could not be read (filled with ``fill``)."""
        p = self.tif.pages[page_idx]
        H, W = p.shape
        if p.is_tiled:
            tl, tw = p.tilelength, p.tilewidth
        else:
            tl, tw = p.rowsperstrip, W
        ntx = -(-W // tw)
        out = np.full((y1 - y0, x1 - x0), fill, dtype=p.dtype)
        failed = []
        fh = self.tif.filehandle
        for ty in range(y0 // tl, (y1 - 1) // tl + 1):
            for tx in range(x0 // tw, (x1 - 1) // tw + 1):
                i = ty * ntx + tx
                Y0, X0 = ty * tl, tx * tw
                ya, yb, xa, xb = max(y0, Y0), min(y1, Y0 + tl, H), max(x0, X0), min(x1, X0 + tw, W)
                try:
                    fh.seek(p.dataoffsets[i])
                    data = fh.read(p.databytecounts[i])
                    if len(data) != p.databytecounts[i]:
                        raise IOError(f"short read: {len(data)} of {p.databytecounts[i]} bytes")
                    seg = p.decode(data, i)[0]
                    if seg is None:
                        raise ValueError("decode returned nothing")
                    seg = np.asarray(seg)
                    seg = seg.reshape(seg.shape[-3], seg.shape[-2])
                    out[ya - y0: yb - y0, xa - x0: xb - x0] = seg[ya - Y0: yb - Y0, xa - X0: xb - X0]
                except Exception as e:
                    failed.append(dict(page=page_idx, tile=i, slide_y0=ya, slide_y1=yb, slide_x0=xa, slide_x1=xb,
                                       error=f"{type(e).__name__}: {str(e)[:160]}"))
        return out, failed


def number_by_rows(tissueframe, region_col="region1", row_gap=0.5):
    """Map old region label -> new number, left to right within rows, rows top to bottom.

    Regions are sorted by centroid y; a new row starts where the next centroid is more than
    ``row_gap`` x the median region height below the previous one. Within a row: by centroid x.
    Returns (mapping dict, DataFrame with region, row, x, y).
    """
    g = tissueframe.groupby(region_col)
    c = g[["x", "y"]].mean()
    height = g["y"].max() - g["y"].min() + 1
    c = c.sort_values("y")
    jump = c["y"].diff().fillna(0) > row_gap * float(height.median())
    c["row"] = jump.cumsum().astype(int) + 1
    c = c.sort_values(["row", "x"])
    c["new"] = np.arange(1, len(c) + 1)
    mapping = dict(zip(c.index, c["new"]))
    return mapping, c.rename_axis("old").reset_index()


def region_boxes(tissueframe, region_ids, region_col, downscale_factor, padding, full_h, full_w):
    """Full-resolution boxes (as notebook 01 crops them) and the share of the region's pixels in its
    largest connected part (< 1 = more than one piece, e.g. a merged region)."""
    from scipy import ndimage as ndi

    rows = []
    for rid, t in tissueframe[tissueframe[region_col].isin(set(region_ids))].groupby(region_col):
        ymin = int(max(0, int(t["y"].min()) * downscale_factor - padding))
        ymax = int(min(full_h, int(t["y"].max()) * downscale_factor + padding))
        xmin = int(max(0, int(t["x"].min()) * downscale_factor - padding))
        xmax = int(min(full_w, int(t["x"].max()) * downscale_factor + padding))
        yy, xx = t["y"].astype(int).to_numpy(), t["x"].astype(int).to_numpy()
        m = np.zeros((yy.max() - yy.min() + 1, xx.max() - xx.min() + 1), bool)
        m[yy - yy.min(), xx - xx.min()] = True
        lab, n = ndi.label(m, structure=np.ones((3, 3), int))
        sizes = np.bincount(lab.ravel())[1:] if n else np.array([len(t)])
        rows.append(dict(region_id=int(rid), x=xmin, y=ymin, w=xmax - xmin, h=ymax - ymin, n_px=len(t),
                         n_parts=int((sizes >= 0.05 * sizes.sum()).sum()),
                         largest_part=round(float(sizes.max() / sizes.sum()), 3)))
    return pd.DataFrame(rows)


def flag_boxes(df, large=1.5):
    """Flags per region: overlap (box overlaps another box), large (w, h or area > large x median),
    multi_part (more than one tissue piece of >= 5% in the region)."""
    med_w, med_h, med_a = df.w.median(), df.h.median(), (df.w * df.h).median()
    flags = []
    for i, r in df.iterrows():
        f = []
        over = [int(q.region_id) for j, q in df.iterrows() if j != i and r.x < q.x + q.w and q.x < r.x + r.w
                and r.y < q.y + q.h and q.y < r.y + r.h]
        if over:
            f.append("overlap:" + "/".join(map(str, over)))
        if r.w > large * med_w or r.h > large * med_h or r.w * r.h > large * med_a:
            f.append("large")
        if r.n_parts > 1:
            f.append("multi_part")
        flags.append(" ".join(f))
    out = df.copy()
    out["flags"] = flags
    return out


def slide_overview(tif, factor=16):
    """Page 0 (DAPI) of the pyramid level closest to ``factor``x, log-scaled to uint8, and its scale (fx, fy)."""
    s = tif.series[0]
    H, W = s.levels[0].shape[-2:]
    lv = min(s.levels, key=lambda l: abs(W / l.shape[-1] - factor))
    img = np.log1p(lv.pages[0].asarray().astype(np.float32))
    lo, hi = np.percentile(img, [1, 99.8])
    g = (255 * np.clip((img - lo) / (hi - lo + 1e-9), 0, 1)).astype(np.uint8)
    return g, W / g.shape[1], H / g.shape[0]


def write_region_map(tif, boxes, file_tag, out_dir, title=None):
    """Write <file_tag>_region_offsets.csv and <file_tag>_region_map.png (regions drawn on the slide)."""
    from PIL import Image, ImageDraw, ImageFont

    boxes = boxes.sort_values("region_id").copy()
    boxes.insert(0, "region", [f"{file_tag}_reg{int(r):03d}" for r in boxes.region_id])
    csv_path = os.path.join(out_dir, f"{file_tag}_region_offsets.csv")
    boxes.to_csv(csv_path, index=False)
    g, fx, fy = slide_overview(tif)
    try:
        F = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 28)
        Fs = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22)
    except OSError:
        F, Fs = ImageFont.load_default(size=28), ImageFont.load_default(size=22)
    im = Image.fromarray(g).convert("RGB")
    d = ImageDraw.Draw(im)
    for r in boxes.itertuples():
        col = (255, 60, 60) if r.flags else (0, 220, 255)
        x0, y0 = r.x / fx, r.y / fy
        d.rectangle([x0, y0, x0 + r.w / fx, y0 + r.h / fy], outline=col, width=3)
        d.text((x0 + 8, y0 + 6), f"{int(r.region_id):03d}", fill=col, font=F)
        if r.flags:
            d.text((x0 + 8, y0 + 38), r.flags, fill=col, font=Fs)
    cv = Image.new("RGB", (max(im.width, 1200), im.height + 50), "white")
    cv.paste(im, (0, 50))
    n_flag = int((boxes["flags"] != "").sum())
    ImageDraw.Draw(cv).text((10, 12), f"{title or file_tag}: {len(boxes)} regions; red = flagged ({n_flag})",
                            fill=(0, 55, 84), font=Fs)
    png_path = os.path.join(out_dir, f"{file_tag}_region_map.png")
    cv.save(png_path)
    return csv_path, png_path
