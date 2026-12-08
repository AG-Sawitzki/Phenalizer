"""Tissue extractor (notebook 01), version 2 helpers. Switched on per project in settings.yaml:

    tissue_extraction:
      reader: tiles          # page (default): decode whole pages; tiles: only the tiles inside each region
      numbering: rows        # y_then_x (default): old order; rows: left to right, top to bottom
      row_gap: 0.5           # rows: a new row starts where the centroid y jumps by > row_gap x median height
      region_map: true       # write <slide>_region_map.png and <slide>_region_offsets.csv
      region_preview: true   # after detection: <slide>_region_preview.png/.csv, crop boxes at `padding`
      merge_overlapping: false  # default: overlapping regions stay separate (shown red in the preview)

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


# ------------------------------------------------------------------ crop manifest
# <slide>_handover.csv next to the crops: one row per region TIFF (file, bytes, sha256). Written by the crop cell
# of notebook 01 (utils.extract_regions_from_spec_table) in the folder it writes to, and again by
# tools/handover_crops.py in the final folder; the handover checks its copy against the staging manifest.
MANIFEST_COLUMNS = ["file", "bytes", "sha256"]


def manifest_path(folder, slide):
    """``<folder>/<slide>_handover.csv`` (``slide`` = file stem of the qptiff)."""
    return os.path.join(str(folder), f"{slide}_handover.csv")


def sha256_file(path, block=64 << 20):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def manifest_row(folder, name):
    """Manifest row of the file ``<folder>/<name>``."""
    path = os.path.join(str(folder), name)
    return {"file": name, "bytes": os.path.getsize(path), "sha256": sha256_file(path)}


def read_manifest(folder, slide):
    """{file: (bytes, sha256)} of ``<slide>_handover.csv`` in ``folder``, or None if there is none."""
    path = manifest_path(folder, slide)
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path, dtype={"file": str, "sha256": str})
    return {r.file: (int(r.bytes), r.sha256) for r in df.itertuples(index=False)}


def write_manifest(folder, slide, rows):
    """Write ``<slide>_handover.csv`` (sorted by file; replaces an older one). Returns its path."""
    path = manifest_path(folder, slide)
    df = pd.DataFrame(list(rows), columns=MANIFEST_COLUMNS).sort_values("file")
    df.to_csv(path + ".part", index=False)
    os.replace(path + ".part", path)
    return path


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
    """Flags per region: overlap (box overlaps another box), large (w, h or area > large x median;
    ``large=None``: not checked), multi_part (more than one tissue piece of >= 5% in the region)."""
    med_w, med_h, med_a = df.w.median(), df.h.median(), (df.w * df.h).median()
    flags = []
    for i, r in df.iterrows():
        f = []
        over = [int(q.region_id) for j, q in df.iterrows() if j != i and r.x < q.x + q.w and q.x < r.x + r.w
                and r.y < q.y + q.h and q.y < r.y + r.h]
        if over:
            f.append("overlap:" + "/".join(map(str, over)))
        if large is not None and (r.w > large * med_w or r.h > large * med_h or r.w * r.h > large * med_a):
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


def _fonts():
    from PIL import ImageFont
    try:
        return (ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 28),
                ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22))
    except OSError:
        return ImageFont.load_default(size=28), ImageFont.load_default(size=22)


def _draw_regions(g, fx, fy, boxes, header, inner=None, outline=None):
    """Slide overview ``g`` (uint8) with the region boxes: thick box (cyan, red if flagged) with number and
    flags; optional ``inner`` boxes (thin, grey: e.g. the tissue extent without padding) and ``outline``
    (bool mask of the overview's size: e.g. the edges of the watershed mask, drawn yellow)."""
    from PIL import Image, ImageDraw

    F, Fs = _fonts()
    rgb = np.dstack([g, g, g])
    if outline is not None:
        rgb[outline] = (255, 210, 0)
    im = Image.fromarray(rgb)
    d = ImageDraw.Draw(im)
    if inner is not None:
        for r in inner.itertuples():
            x0, y0 = r.x / fx, r.y / fy
            d.rectangle([x0, y0, x0 + r.w / fx, y0 + r.h / fy], outline=(170, 170, 170), width=1)
    for r in boxes.itertuples():
        col = (255, 60, 60) if r.flags else (0, 220, 255)
        x0, y0 = r.x / fx, r.y / fy
        d.rectangle([x0, y0, x0 + r.w / fx, y0 + r.h / fy], outline=col, width=3)
        d.text((x0 + 8, y0 + 6), f"{int(r.region_id):03d}", fill=col, font=F)
        if r.flags:
            d.text((x0 + 8, y0 + 38), r.flags, fill=col, font=Fs)
    top = 50 if "\n" not in header else 50 + 28 * header.count("\n")
    cv = Image.new("RGB", (max(im.width, 1200), im.height + top), "white")
    cv.paste(im, (0, top))
    if "\n" in header:
        ImageDraw.Draw(cv).multiline_text((10, 12), header, fill=(0, 55, 84), font=Fs, spacing=6)
    else:
        ImageDraw.Draw(cv).text((10, 12), header, fill=(0, 55, 84), font=Fs)
    return cv


def write_region_map(tif, boxes, file_tag, out_dir, title=None):
    """Write <file_tag>_region_offsets.csv and <file_tag>_region_map.png (regions drawn on the slide)."""
    boxes = boxes.sort_values("region_id").copy()
    boxes.insert(0, "region", [f"{file_tag}_reg{int(r):03d}" for r in boxes.region_id])
    csv_path = os.path.join(out_dir, f"{file_tag}_region_offsets.csv")
    boxes.to_csv(csv_path, index=False)
    g, fx, fy = slide_overview(tif)
    n_flag = int((boxes["flags"] != "").sum())
    cv = _draw_regions(g, fx, fy, boxes, f"{title or file_tag}: {len(boxes)} regions; red = flagged ({n_flag})")
    png_path = os.path.join(out_dir, f"{file_tag}_region_map.png")
    cv.save(png_path)
    return csv_path, png_path


def mask_edges(tissueframe, region_col, downscale_factor, full_h, full_w, out_shape):
    """Edges of the watershed regions (tissueframe pixels, downscaled grid) at the size ``out_shape``
    of the slide overview: True where a pixel's region differs from its right or lower neighbour."""
    from PIL import Image

    gh, gw = -(-full_h // downscale_factor), -(-full_w // downscale_factor)
    lab = np.zeros((gh, gw), np.int32)
    t = tissueframe
    lab[t["y"].astype(int).clip(0, gh - 1), t["x"].astype(int).clip(0, gw - 1)] = t[region_col].astype(np.int32)
    big = np.asarray(Image.fromarray(lab).resize((out_shape[1], out_shape[0]), Image.NEAREST))
    e = np.zeros(big.shape, bool)
    e[:, :-1] |= big[:, :-1] != big[:, 1:]
    e[:-1, :] |= big[:-1, :] != big[1:, :]
    e[1:, :] |= e[:-1, :].copy()          # 2 px wide, visible when the PNG is scaled down
    e[:, 1:] |= e[:, :-1].copy()
    return e


def write_region_preview(tif, tissueframe, region_col, downscale_factor, padding, file_tag, out_dir, title=None):
    """Before extraction: <file_tag>_region_preview.png and .csv with the crop boxes at ``padding``.

    Thick box = what will be cropped (padding included; red if it overlaps another box, is unusually
    large or holds more than one tissue piece), thin grey box = the tissue extent (padding 0), yellow =
    edges of the watershed mask. Use it to choose ``padding``: too wide and boxes run into neighbours,
    and tight enough to keep close tissue pieces in separate crops.
    """
    s = tif.series[0]
    H, W = s.levels[0].shape[-2:]
    ids = sorted(int(r) for r in tissueframe[region_col].unique())
    # no 'large' flag: all detected pieces are shown, specks included, so the median size means little
    boxes = flag_boxes(region_boxes(tissueframe, ids, region_col, downscale_factor, padding, H, W), large=None)
    tight = region_boxes(tissueframe, ids, region_col, downscale_factor, 0, H, W)
    g, fx, fy = slide_overview(tif)
    edges = mask_edges(tissueframe, region_col, downscale_factor, H, W, g.shape)
    n_flag = int((boxes["flags"] != "").sum())
    header = (f"{title or file_tag}: {len(boxes)} regions, padding {padding} px\n"
              f"thick = crop box (red = overlap / more than one piece: {n_flag}), "
              f"thin grey = tissue extent, yellow = watershed mask")
    cv = _draw_regions(g, fx, fy, boxes, header, inner=tight, outline=edges)
    out = boxes.copy()
    out.insert(0, "region", [f"{file_tag}_reg{int(r):03d}" for r in out.region_id])
    out.insert(len(out.columns) - 1, "padding", padding)
    csv_path = os.path.join(out_dir, f"{file_tag}_region_preview.csv")
    out.to_csv(csv_path, index=False)
    png_path = os.path.join(out_dir, f"{file_tag}_region_preview.png")
    cv.save(png_path)
    return csv_path, png_path


def merge_overlapping(file_path, tissueframes_sorted_by_idx, region_col, downscale_factor, padding):
    """Merge regions whose crop boxes (at ``padding``) overlap into one region (the lowest number keeps
    its number; the others disappear, so numbering gets gaps). Off by default (``merge_overlapping``):
    merged pieces cannot be told apart later, e.g. a broken-off piece next to its core then adds distances
    across the tear to every distance measurement. Returns (new dict of tissueframes, list of merges)."""
    import tifffile

    out, merges = {}, []
    for idx in sorted(tissueframes_sorted_by_idx):
        tf = tissueframes_sorted_by_idx[idx].copy()
        with tifffile.TiffFile(file_path[idx]) as tif:
            H, W = tif.series[0].levels[0].shape[-2:]
        ids = sorted(int(r) for r in tf[region_col].unique())
        b = region_boxes(tf, ids, region_col, downscale_factor, padding, H, W).set_index("region_id")
        parent = {i: i for i in ids}

        def find(i):
            while parent[i] != i:
                i = parent[i]
            return i
        for i in ids:
            for j in ids:
                if i < j:
                    p, q = b.loc[i], b.loc[j]
                    if p.x < q.x + q.w and q.x < p.x + p.w and p.y < q.y + q.h and q.y < p.y + p.h:
                        a, c = find(i), find(j)
                        parent[max(a, c)] = min(a, c)
        mapping = {i: find(i) for i in ids}
        groups = {}
        for i, r in mapping.items():
            groups.setdefault(r, []).append(i)
        for r, g in groups.items():
            if len(g) > 1:
                merges.append(dict(idx=idx, file=os.path.basename(file_path[idx]), into=r, merged=g))
                print(f"[{idx}] merged {g} -> {r} (crop boxes overlap at padding {padding})")
        tf[region_col] = tf[region_col].astype(int).map(mapping)
        out[idx] = tf
    if not merges:
        print("no overlapping crop boxes, nothing merged")
    return out, merges


def region_previews(file_path, tissueframes_sorted_by_idx, out_dir, region_col, downscale_factor, padding):
    """write_region_preview for every detected slide; prints the flagged regions per slide."""
    import tifffile

    paths = []
    for idx in sorted(tissueframes_sorted_by_idx):
        fp = file_path[idx]
        file_tag = os.path.splitext(os.path.basename(fp))[0]
        with tifffile.TiffFile(fp) as tif:
            csv_path, png_path = write_region_preview(tif, tissueframes_sorted_by_idx[idx], region_col,
                                                      downscale_factor, padding, file_tag, out_dir,
                                                      title=f"[{idx}] {os.path.basename(fp)}")
        flagged = pd.read_csv(csv_path).fillna("")
        flagged = flagged[flagged["flags"] != ""]
        print(f"[{idx}] {png_path}")
        for r in flagged.itertuples():
            print(f"     reg{int(r.region_id):03d}: {r.flags}")
        paths.append(png_path)
    return paths


# ---------------------------------------------------------------- box map (detection, notebook 01)
BOX_COLOR = "cyan"


def slide_label(file_name):
    """Short slide name for titles: the ``TMA<n>`` token of the file name, else the file stem."""
    import re
    base = os.path.basename(str(file_name))
    m = re.search(r"(?<![A-Za-z0-9])TMA\d+(?![0-9])", base)
    return m.group(0) if m else base.split(".")[0]


def match_slides(file_names, names):
    """Indices of the files whose name contains one of ``names`` as a whole token ("TMA1" never matches
    TMA10), or equals it (file name or stem). Stops on a name that matches no file."""
    import re
    hits, unmatched = [], []
    for name in names:
        pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(str(name)) + r"(?![A-Za-z0-9])")
        found = [i for i, f in enumerate(file_names)
                 if os.path.basename(str(f)) == name or pat.search(os.path.basename(str(f)))]
        if not found:
            unmatched.append(name)
        hits += [i for i in found if i not in hits]
    if unmatched:
        raise ValueError(f"map_slides: {unmatched} match no slide. Slides: "
                         f"{[slide_label(f) for f in file_names]}")
    return sorted(hits)


def box_table(tissueframe, region_col="region1"):
    """One row per region: min/max x and y of its pixels (downscaled grid, inclusive), label = region number."""
    g = tissueframe.groupby(region_col).agg(x0=("x", "min"), x1=("x", "max"), y0=("y", "min"), y1=("y", "max"))
    g = g.astype(int).reset_index().rename(columns={region_col: "region"})
    g["region"] = g["region"].astype(int)
    return g.sort_values("region").reset_index(drop=True)


def stretch(im, low=1.0, high=99.5, gamma=0.5):
    """Contrast stretch to the low/high percentile, then gamma (0.5 brightens dim punches)."""
    im = np.asarray(im, dtype=float)
    lo, hi = np.percentile(im, [low, high])
    out = np.clip((im - lo) / (hi - lo), 0, 1) if hi > lo else np.zeros_like(im)
    return out ** gamma


def plot_region_box_map(file_path, resized_im_by_file, tissueframes_sorted_by_idx, cutoffs, out_dir, filename,
                        map_slides=None, region_col="region1", show=True):
    """Box map of the detected regions, to see missed or cut punches while tuning the per-slide cut-offs.

    Per slide: the downscaled tissue-finding image (``resized_im_by_file``; 1st-99.5th percentile stretch,
    gamma 0.5), one cyan box per region (min/max x and y of the region's pixels in the tissueframe) labelled
    with the region number = the number its crop gets (``<slide>_reg<NNN>.tif``, region_offsets.csv), title:
    TMA name, region count, lower/upper cut-off. All slides side by side in one PNG.

    Parameters
    ----------
    cutoffs : dict {idx: (lower, upper)} or DataFrame with columns idx, lower_cutoff, upper_cutoff
        (summary_df of detect_tissue_ROIs).
    filename : str
        PNG name in ``out_dir`` (e.g. settings.output_name("region_maps_all_TMA.png")).
    map_slides : list of str | None
        None: every detected slide. Else only these slides (e.g. ["TMA6"], matched as a whole token of the
        file name), drawn larger; "all_TMA" in ``filename`` is replaced by the names (region_maps_TMA6.png).
    show : bool
        plt.show() the figure (notebook); False closes it (batch, tests).

    Returns
    -------
    png_path : str
    boxes : DataFrame, one row per drawn box: idx, slide, region, x0, x1, y0, y1 (downscaled px, inclusive).
    """
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib.patches import Rectangle

    if hasattr(cutoffs, "itertuples"):
        cutoffs = {int(r.idx): (float(r.lower_cutoff), float(r.upper_cutoff)) for r in cutoffs.itertuples()}
    idx_list = sorted(tissueframes_sorted_by_idx)
    if map_slides:
        names = [str(n) for n in map_slides]
        wanted = match_slides([file_path[i] for i in idx_list], names)
        idx_list = [idx_list[i] for i in wanted]
        tag = "_".join(names)
        stem, ext = os.path.splitext(filename)
        filename = stem.replace("all_TMA", tag) + ext if "all_TMA" in stem else f"{stem}_{tag}{ext}"
    if not idx_list:
        raise ValueError("plot_region_box_map: no detected slide to draw")

    images = {i: resized_im_by_file[os.path.basename(str(file_path[i]))] for i in idx_list}
    # size: every image pixel gets >= `scale` output pixels (single punches readable), within PNG limits
    dpi = 150
    scale = 4.0 if map_slides else 2.0
    max_w = max(im.shape[1] for im in images.values())
    max_h = max(im.shape[0] for im in images.values())
    scale = min(scale, 30000 / (max_w * len(idx_list)), 30000 / max_h)
    panel_w, panel_h = max_w * scale / dpi, max_h * scale / dpi
    fontsize = max(6.0, min(14.0, 2.2 * scale))
    fig, axes = plt.subplots(1, len(idx_list), figsize=(panel_w * len(idx_list), panel_h + 0.6), dpi=dpi,
                             squeeze=False, constrained_layout=True)
    rows = []
    for ax, idx in zip(axes[0], idx_list):
        fname = os.path.basename(str(file_path[idx]))
        boxes = box_table(tissueframes_sorted_by_idx[idx], region_col)
        ax.imshow(stretch(images[idx]), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        for b in boxes.itertuples():
            ax.add_patch(Rectangle((b.x0 - 0.5, b.y0 - 0.5), b.x1 - b.x0 + 1, b.y1 - b.y0 + 1,
                                   fill=False, edgecolor=BOX_COLOR, linewidth=0.8))
            t = ax.text(b.x0 - 0.5, b.y0 - 1.0, str(b.region), color=BOX_COLOR, fontsize=fontsize,
                        fontweight="bold", ha="left", va="bottom")
            t.set_path_effects([pe.Stroke(linewidth=2.0, foreground="black"), pe.Normal()])
            rows.append(dict(idx=idx, slide=fname, region=b.region, x0=b.x0, x1=b.x1, y0=b.y0, y1=b.y1))
        lo, hi = cutoffs.get(idx, (float("nan"), float("nan")))
        ax.set_title(f"{slide_label(fname)} | {len(boxes)} regions | cut-off {lo:g} / {hi:g}\n{fname}",
                     fontsize=fontsize + 2)
        ax.set_axis_off()
    png_path = os.path.join(str(out_dir), filename)
    fig.savefig(png_path, dpi=dpi)
    print(f"box map: {png_path}")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return png_path, pd.DataFrame(rows, columns=["idx", "slide", "region", "x0", "x1", "y0", "y1"])
