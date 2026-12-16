"""Tissue extractor (notebook 01), version 2 helpers. Switched on per project in settings.yaml:

    tissue_extraction:
      reader: tiles          # page (default): decode whole pages; tiles: only the tiles inside each region
      numbering: rows        # y_then_x (default): old order; rows: left to right, top to bottom
      row_gap: 0.5           # rows: a new row starts where the centroid y jumps by > row_gap x median height
      region_map: true       # write <slide>_region_map.png and <slide>_region_offsets.csv
      region_preview: true   # after detection: <slide>_region_preview.png/.csv, crop boxes at `padding`
      merge_overlapping: false  # default: overlapping regions stay separate (shown red in the preview)
      normalise: glass       # minmax (default): tissue-find image scaled min..max; glass: relative to the glass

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
# <slide>_handover.csv next to the crops = the current crops of the slide and how they were made. One row per region
# TIFF (file, bytes, sha256). Written by the crop cell of notebook 01 (utils.extract_regions_from_spec_table) in the
# folder it writes to, and again by tools/handover_crops.py in the final folder; the handover checks its copy against
# the staging manifest. Whoever writes crops into a folder keeps its manifest right; a .tif of a slide with a manifest
# that is not listed in it is stale (segstate: never segmented). The crop cell renames the files of regions it no
# longer writes to <name>.stale (never deletes).
# MANIFEST_COLUMNS are the first three columns, the only ones segstate and read_manifest use. The crop cell adds the
# record of how each crop was made (RECORD_COLUMNS: per region, then per slide = the same value on every row); the
# handover carries every extra column over unchanged and adds handed_over_at. Old 3-column manifests stay readable.
MANIFEST_COLUMNS = ["file", "bytes", "sha256"]
RECORD_COLUMNS = ["region_id", "y0", "x0", "h", "w",
                  "normalise", "lower_cutoff", "upper_cutoff", "sigma", "downscale_factor", "padding", "channels",
                  "regions", "glass_level", "glass_anchor", "qptiff", "settings_sha256", "code_commit", "written_at"]
STALE_SUFFIX = ".stale"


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


def read_manifest_table(folder, slide):
    """``<slide>_handover.csv`` of ``folder`` as a DataFrame with every column (as text, nothing converted), or None."""
    path = manifest_path(folder, slide)
    if not os.path.exists(path):
        return None
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def write_manifest(folder, slide, rows):
    """Write ``<slide>_handover.csv`` (sorted by file; replaces an older one). Returns its path.

    ``rows``: dicts with at least MANIFEST_COLUMNS; further keys become further columns, in the order they first
    appear (MANIFEST_COLUMNS always first)."""
    rows = list(rows)
    extra = []
    for r in rows:
        extra += [k for k in r if k not in MANIFEST_COLUMNS and k not in extra]
    path = manifest_path(folder, slide)
    df = pd.DataFrame(rows, columns=MANIFEST_COLUMNS + extra).sort_values("file")
    df.to_csv(path + ".part", index=False)
    os.replace(path + ".part", path)
    return path


def code_commit():
    """``git rev-parse --short HEAD`` of the checkout this package is imported from, else "unknown"."""
    import subprocess
    try:
        out = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=20,
                             cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    return out.stdout.strip() if out.returncode == 0 and out.stdout.strip() else "unknown"


def crop_record(settings, file_path, cutoff_table, scaling=None):
    """{qptiff file name: the settings values of the crop record} for notebook 01's crop cell
    (utils.extract_regions_from_spec_table(record=...)): normalise, lower/upper_cutoff, sigma, channels (joined
    with ","), regions (the spec as written in settings.yaml), glass_level and glass_anchor (glass mode: from
    ``scaling`` = the tissue-find images' .scaling; else empty), settings_sha256 (whole settings file).
    Region box, padding, downscale_factor, qptiff, code_commit and written_at are added by the crop function."""
    te = settings["tissue_extraction"]
    slides = te["slides"] or {}
    cut = {int(r.idx): (r.lower_cutoff, r.upper_cutoff) for r in cutoff_table.itertuples(index=False)}
    settings_sha = sha256_file(settings.path)
    out = {}
    for idx, fp in enumerate(file_path):
        name = os.path.basename(fp)
        regions = (slides.get(name) or {}).get("regions")
        if isinstance(regions, (list, tuple)):
            regions = ",".join(str(r) for r in regions)
        info = (scaling or {}).get(name) or {}
        glass = info.get("normalise") == "glass"
        lo, hi = cut.get(idx, ("", ""))
        out[name] = {"normalise": te["normalise"], "lower_cutoff": lo, "upper_cutoff": hi, "sigma": te["sigma"],
                     "channels": ",".join(str(c) for c in te["channels"]),
                     "regions": "" if regions is None else str(regions),
                     "glass_level": info.get("glass", "") if glass else "",
                     "glass_anchor": info.get("anchor", "") if glass else "",
                     "settings_sha256": settings_sha}
    return out


_REGION_FILE = r"^{tag}_reg(?P<num>\d+)(?:[._].*)?$"


def region_files(folder, tag):
    """{region prefix '<tag>_regNNN': [file names]} of the files of one slide's regions in ``folder`` (the region
    TIFF and its per-region files, e.g. <tag>_reg043.tif, <tag>_reg043.display.json; .stale files included).
    Not the slide's own files (<tag>_region_map.png, _region_offsets.csv, _handover.csv ...)."""
    import re
    rx = re.compile(_REGION_FILE.format(tag=re.escape(tag)))
    out = {}
    for f in sorted(os.listdir(str(folder))):
        m = rx.match(f)
        if m and os.path.isfile(os.path.join(str(folder), f)):
            out.setdefault(f"{tag}_reg{m.group('num')}", []).append(f)
    return out


def mark_stale(folder, tag, keep):
    """Rename every file of slide ``tag``'s regions whose region TIFF is not in ``keep`` (file names of the new
    manifest) to ``<name>.stale``, in place, replacing an older .stale of the same name. Returns the new names."""
    keep = set(keep)
    done = []
    for prefix, files in region_files(folder, tag).items():
        if prefix + ".tif" in keep:
            continue
        for f in files:
            if f.endswith(STALE_SUFFIX):
                continue
            src = os.path.join(str(folder), f)
            os.replace(src, src + STALE_SUFFIX)
            done.append(f + STALE_SUFFIX)
    return sorted(done)


def remove_own_stale(folder, tif_name):
    """A region written again: remove the .stale files of that region (``tif_name`` = <tag>_regNNN.tif)."""
    prefix = tif_name[:-4] if tif_name.endswith(".tif") else tif_name
    tag, _, num = prefix.rpartition("_reg")
    removed = []
    for f in region_files(folder, tag).get(prefix, []):
        if f.endswith(STALE_SUFFIX):
            os.remove(os.path.join(str(folder), f))
            removed.append(f)
    return removed


# ------------------------------------------------------------------ tissue finding (notebook 01)
NORMALISE = ("minmax", "glass")


def recorded_blocks(img, factor):
    """Per block of ``factor`` x ``factor`` px (the grid of downscale_local_mean): the number of pixels that are
    not exactly 0, and the block's real pixel count (edge blocks are smaller). Strip by strip, no copy of ``img``."""
    H, W = img.shape
    gh, gw = -(-H // factor), -(-W // factor)
    starts = np.arange(0, W, factor)
    widths = np.minimum(factor, W - starts)
    nonzero = np.empty((gh, gw), np.int64)
    size = np.empty((gh, gw), np.int64)
    for by in range(gh):
        strip = img[by * factor:(by + 1) * factor]
        nonzero[by] = np.add.reduceat(np.count_nonzero(strip, axis=0), starts)
        size[by] = strip.shape[0] * widths
    return nonzero, size


def glass_level(values):
    """(glass, otsu): Otsu threshold of ``values`` (recorded pixels), glass = median of the values below it.

    The lower Otsu class is the glass (plus faint background); its median does not depend on how much of the
    recorded area is tissue, i.e. on whether the slide was scanned whole or punch by punch. The threshold is
    computed on log intensities: on the linear scale one very bright punch (a control) draws it up between the
    ordinary tissue and that punch."""
    from skimage.filters import threshold_otsu

    v = np.asarray(values, dtype=float).ravel()
    if v.size == 0:
        raise ValueError("glass_level: no recorded pixels")
    if v.min() == v.max():
        return float(v[0]), float(v[0])
    t = float(np.exp(threshold_otsu(np.log(np.maximum(v, np.finfo(float).tiny)))))
    t = min(max(t, float(v.min())), float(v.max()))   # exp(log) round-off must not leave the value range
    return float(np.median(v[v <= t])), t


def tissue_find_image(combined, downscale_factor, sigma, normalise="minmax"):
    """The tissue-find image of one slide from its full-resolution composite (max over the channels).

    Returns (image, recorded, info): image in [0, 1] on the downscaled grid; recorded = bool mask, False for
    blocks whose pixels were mostly exactly 0 (tiles the scanner's tissue finder skipped); info = dict.

    * ``minmax`` (default, the old behaviour): mean per block, Gaussian, scaled from min to max. recorded is
      all True (it is not used for the scaling).
    * ``glass``: pixels that are exactly 0 are ignored: a block's value is the mean of its non-zero pixels,
      a block is recorded if more than half of its pixels are non-zero. Not-recorded blocks are filled with
      the glass level before the Gaussian (no dark rim around skipped tiles) and set to 0 afterwards.
      Scaled as (x - glass) / (anchor - glass), clipped to [0, 1]: glass = median of the recorded pixels below
      their Otsu threshold, anchor = median of the recorded pixels above it (the tissue), so one very bright
      punch (a control) does not set the scale; about half of the tissue pixels are at 1. The cut-offs then
      mean the same on every slide: a fraction of the typical tissue brightness above the glass.
      info: glass, anchor, otsu, recorded_share, tissue_at_1 (share of the tissue pixels clipped to 1).
    """
    from skimage.exposure import rescale_intensity
    from skimage.filters import gaussian
    from skimage.transform import downscale_local_mean

    if normalise not in NORMALISE:
        raise ValueError(f"normalise must be one of {NORMALISE}, not {normalise!r}")
    small = downscale_local_mean(combined, (downscale_factor, downscale_factor))
    if normalise == "minmax":
        filtered = gaussian(small, sigma=sigma)
        image = rescale_intensity(filtered, out_range=(0, 1))
        return image, np.ones(image.shape, bool), {"normalise": "minmax"}

    nonzero, size = recorded_blocks(combined, downscale_factor)
    recorded = nonzero * 2 > size
    if not recorded.any():
        raise ValueError("tissue_find_image: every block is (mostly) 0, nothing recorded")
    # downscale_local_mean pads with 0 and divides by factor^2: block sum / non-zero count = mean of the non-zero px
    mean_nz = np.zeros(small.shape, float)
    np.divide(small * float(downscale_factor * downscale_factor), nonzero, out=mean_nz, where=nonzero > 0)
    glass0, _ = glass_level(mean_nz[recorded])
    filtered = gaussian(np.where(recorded, mean_nz, glass0), sigma=sigma)
    v = filtered[recorded]
    glass, otsu = glass_level(v)
    tissue = v[v > otsu]
    anchor = float(np.median(tissue)) if tissue.size else float(v.max())
    if anchor > glass:
        image = np.clip((filtered - glass) / (anchor - glass), 0, 1)
        tissue_at_1 = float((tissue >= anchor).mean()) if tissue.size else 0.0
    else:
        image, tissue_at_1 = np.zeros_like(filtered), 0.0
    image[~recorded] = 0
    info = {"normalise": "glass", "glass": glass, "anchor": anchor, "otsu": otsu,
            "recorded_share": float(recorded.mean()), "tissue_at_1": tissue_at_1}
    return image, recorded, info


class TissueImages(dict):
    """{file name: tissue-find image} (what notebook 01 calls resized_im_by_file), plus ``recorded``
    {file name: bool mask of recorded blocks} and ``scaling`` {file name: info of tissue_find_image}."""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.recorded = {}
        self.scaling = {}


# ------------------------------------------------------------------ region selection (settings: regions)
def parse_region_spec(spec, available_ids=None):
    """
    Parse region selection spec strings, e.g.:
      "1-12,!9"            -> 1..12 excluding 9
      "7,8,10,11"          -> explicit list
      "1-5,10-12,!3,!11"   -> mixed include/exclude

    Rules:
    - tokens separated by commas
    - range: A-B
    - exclude: !X or !A-B
    """
    if not spec or not spec.strip():
        raise ValueError("Region spec is empty.")

    include = set()
    exclude = set()

    def expand_token(token):
        token = token.strip()
        if "-" in token:
            parts = token.split("-", 1)
            if len(parts) != 2:
                raise ValueError(f"Invalid range token: {token}")
            a, b = int(parts[0]), int(parts[1])
            if a > b:
                a, b = b, a
            return set(range(a, b + 1))
        return {int(token)}

    for raw in spec.split(","):
        token = raw.strip()
        if not token:
            continue
        if token.startswith("!"):
            vals = expand_token(token[1:].strip())
            exclude.update(vals)
        else:
            vals = expand_token(token)
            include.update(vals)

    selected = include - exclude

    if available_ids is not None:
        available_ids = set(int(x) for x in available_ids)
        selected = selected & available_ids

    return sorted(selected)


def region_spec_dict(region_specs):
    """{idx: spec} from a dict or the region_spec_table of settings.slide_tables (columns idx, region_spec)."""
    if region_specs is None:
        return {}
    if hasattr(region_specs, "itertuples"):
        return {int(r.idx): str(r.region_spec) for r in region_specs.itertuples()}
    return {int(k): v for k, v in dict(region_specs).items()}


def selected_ids(region_specs, idx, ids):
    """The regions of slide ``idx`` chosen in its ``regions`` spec; all ``ids`` if it has none (not chosen yet)."""
    spec = region_spec_dict(region_specs).get(int(idx))
    if spec is None or not str(spec).strip():
        return set(int(i) for i in ids)
    return set(parse_region_spec(str(spec), available_ids=ids))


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
    return pd.DataFrame(rows, columns=["region_id", "x", "y", "w", "h", "n_px", "n_parts", "largest_part"])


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
    """Page 0 (DAPI) of the pyramid level closest to ``factor``x, log-scaled to uint8, and its scale (fx, fy).
    The contrast comes from the recorded pixels only (not exactly 0), so the glass looks the same on every slide,
    whether it was scanned whole or punch by punch."""
    s = tif.series[0]
    H, W = s.levels[0].shape[-2:]
    lv = min(s.levels, key=lambda l: abs(W / l.shape[-1] - factor))
    img = np.log1p(lv.pages[0].asarray().astype(np.float32))
    rec = img[img > 0]
    lo, hi = np.percentile(rec if rec.size else img, [1, 99.8])
    g = (255 * np.clip((img - lo) / (hi - lo + 1e-9), 0, 1)).astype(np.uint8)
    return g, W / g.shape[1], H / g.shape[0]


def _fonts():
    from PIL import ImageFont
    try:
        return (ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 28),
                ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22))
    except OSError:
        return ImageFont.load_default(size=28), ImageFont.load_default(size=22)


def _draw_regions(g, fx, fy, boxes, header, inner=None, outline=None, excluded=None, excluded_outline=None):
    """Slide overview ``g`` (uint8) with the region boxes: thick box (cyan; amber if the only flag is
    "large", red for any other flag) with number and flags; optional ``inner`` boxes (thin, grey: e.g. the
    tissue extent without padding) and ``outline`` (bool mask of the overview's size: e.g. the edges of the
    watershed mask, drawn yellow). Regions not selected: ``excluded_outline`` (their watershed edges) and the
    numbers of ``excluded`` (boxes: region_id, x, y) in grey, no box."""
    from PIL import Image, ImageDraw

    F, Fs = _fonts()
    rgb = np.dstack([g, g, g])
    if excluded_outline is not None:
        rgb[excluded_outline] = (150, 150, 150)
    if outline is not None:
        rgb[outline] = (255, 210, 0)
    im = Image.fromarray(rgb)
    d = ImageDraw.Draw(im)
    if excluded is not None:
        for r in excluded.itertuples():
            d.text((r.x / fx + 4, r.y / fy + 4), f"{int(r.region_id):03d}", fill=(150, 150, 150), font=Fs)
    if inner is not None:
        for r in inner.itertuples():
            x0, y0 = r.x / fx, r.y / fy
            d.rectangle([x0, y0, x0 + r.w / fx, y0 + r.h / fy], outline=(170, 170, 170), width=1)
    for r in boxes.itertuples():
        col = (0, 220, 255) if not r.flags else (255, 180, 0) if r.flags == "large" else (255, 60, 60)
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
    n = {k: sum(k in f for f in boxes["flags"]) for k in ("overlap", "multi_part", "large")}
    # the legend: the flags as flag_boxes defines them
    header = (f"{title or file_tag}: {len(boxes)} regions, {n_flag} flagged\n"
              f"overlap ({n['overlap']}, red) = crop box overlaps another selected box\n"
              f"multi_part ({n['multi_part']}, red) = more than one tissue piece (>= 5%) in the region\n"
              f"large ({n['large']}, amber; red with another flag) = w, h or area > 1.5 x the slide's median box")
    cv = _draw_regions(g, fx, fy, boxes, header)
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


def write_region_preview(tif, tissueframe, region_col, downscale_factor, padding, file_tag, out_dir, title=None,
                         selected=None):
    """Before extraction: <file_tag>_region_preview.png and .csv with the crop boxes at ``padding``.

    Thick box = what will be cropped (padding included; red if it overlaps another box or holds more than one
    tissue piece), thin grey box = the tissue extent (padding 0), yellow = edges of the watershed mask.
    ``selected``: the region ids chosen in the slide's ``regions`` spec (None = all). Regions not selected are
    drawn as a thin grey outline with a grey number only: no crop box, never flagged, and they do not make a
    selected region red. The .csv lists every region, with a column ``selected``.
    Use it to choose ``padding``: too wide and boxes run into neighbours, and tight enough to keep close
    tissue pieces in separate crops.
    """
    s = tif.series[0]
    H, W = s.levels[0].shape[-2:]
    ids = sorted(int(r) for r in tissueframe[region_col].unique())
    sel = set(ids) if selected is None else set(int(i) for i in selected) & set(ids)
    excl = [i for i in ids if i not in sel]
    allb = region_boxes(tissueframe, ids, region_col, downscale_factor, padding, H, W)
    # no 'large' flag: all detected pieces are shown, specks included, so the median size means little
    boxes = flag_boxes(allb[allb.region_id.isin(sel)].reset_index(drop=True), large=None)
    tight = region_boxes(tissueframe, sorted(sel), region_col, downscale_factor, 0, H, W)
    tight_ex = region_boxes(tissueframe, excl, region_col, downscale_factor, 0, H, W)
    g, fx, fy = slide_overview(tif)
    in_sel = tissueframe[region_col].astype(int).isin(sel)
    edges = mask_edges(tissueframe[in_sel], region_col, downscale_factor, H, W, g.shape)
    edges_ex = mask_edges(tissueframe[~in_sel], region_col, downscale_factor, H, W, g.shape) if excl else None
    n_flag = int((boxes["flags"] != "").sum())
    header = (f"{title or file_tag}: {len(sel)} selected regions, {len(excl)} excluded (grey), padding {padding} px\n"
              f"thick = crop box (red = overlap / more than one piece among the selected: {n_flag}), "
              f"thin grey = tissue extent, yellow = watershed mask")
    cv = _draw_regions(g, fx, fy, boxes, header, inner=tight, outline=edges, excluded=tight_ex,
                       excluded_outline=edges_ex)
    flags = dict(zip(boxes["region_id"], boxes["flags"]))
    out = allb.copy()
    out.insert(0, "region", [f"{file_tag}_reg{int(r):03d}" for r in out.region_id])
    out["padding"] = padding
    out["flags"] = [flags.get(int(r), "") for r in out.region_id]
    out["selected"] = [int(r) in sel for r in out.region_id]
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


def region_previews(file_path, tissueframes_sorted_by_idx, out_dir, region_col, downscale_factor, padding,
                    region_specs=None):
    """write_region_preview for every detected slide; prints the flagged regions per slide.
    ``region_specs``: {idx: spec} or the region_spec_table of settings.slide_tables; regions outside a slide's
    spec are drawn grey (a slide without spec: all regions selected)."""
    import tifffile

    paths = []
    for idx in sorted(tissueframes_sorted_by_idx):
        fp = file_path[idx]
        file_tag = os.path.splitext(os.path.basename(fp))[0]
        with tifffile.TiffFile(fp) as tif:
            tf = tissueframes_sorted_by_idx[idx]
            sel = selected_ids(region_specs, idx, tf[region_col].astype(int).unique())
            csv_path, png_path = write_region_preview(tif, tf, region_col, downscale_factor, padding, file_tag,
                                                      out_dir, title=f"[{idx}] {os.path.basename(fp)}", selected=sel)
        flagged = pd.read_csv(csv_path).fillna("")
        flagged = flagged[flagged["flags"] != ""]
        print(f"[{idx}] {png_path}")
        for r in flagged.itertuples():
            print(f"     reg{int(r.region_id):03d}: {r.flags}")
        paths.append(png_path)
    return paths


# ---------------------------------------------------------------- box map (detection, notebook 01)
BOX_COLOR = "cyan"
EXCLUDED_COLOR = "#9a9a9a"    # regions outside the slide's regions spec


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


def stretch(im, low=1.0, high=99.5, gamma=0.5, recorded=None):
    """Contrast stretch to the low/high percentile, then gamma (0.5 brightens dim punches). The percentiles come
    from the recorded pixels only: ``recorded`` (bool mask) if given, else the pixels that are not 0, so areas
    the scanner skipped do not set the contrast."""
    im = np.asarray(im, dtype=float)
    v = im[recorded] if recorded is not None else im[im > 0]
    lo, hi = np.percentile(v if v.size else im, [low, high])
    out = np.clip((im - lo) / (hi - lo), 0, 1) if hi > lo else np.zeros_like(im)
    return out ** gamma


def plot_region_box_map(file_path, resized_im_by_file, tissueframes_sorted_by_idx, cutoffs, out_dir, filename,
                        map_slides=None, region_col="region1", show=True, region_specs=None):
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
    region_specs : {idx: spec} | region_spec_table of settings.slide_tables | None
        Regions outside a slide's ``regions`` spec get a thin grey box and a grey number; the title counts them.
        None, or a slide without spec: every region is drawn cyan.

    Returns
    -------
    png_path : str
    boxes : DataFrame, one row per drawn box: idx, slide, region, x0, x1, y0, y1 (downscaled px, inclusive),
        selected.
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
    recorded_by_file = getattr(resized_im_by_file, "recorded", {})
    rows = []
    for ax, idx in zip(axes[0], idx_list):
        fname = os.path.basename(str(file_path[idx]))
        boxes = box_table(tissueframes_sorted_by_idx[idx], region_col)
        sel = selected_ids(region_specs, idx, boxes.region)
        ax.imshow(stretch(images[idx], recorded=recorded_by_file.get(fname)), cmap="gray", vmin=0, vmax=1,
                  interpolation="nearest")
        for b in boxes.itertuples():
            on = int(b.region) in sel
            col = BOX_COLOR if on else EXCLUDED_COLOR
            ax.add_patch(Rectangle((b.x0 - 0.5, b.y0 - 0.5), b.x1 - b.x0 + 1, b.y1 - b.y0 + 1,
                                   fill=False, edgecolor=col, linewidth=0.8 if on else 0.4))
            t = ax.text(b.x0 - 0.5, b.y0 - 1.0, str(b.region), color=col, fontsize=fontsize,
                        fontweight="bold" if on else "normal", ha="left", va="bottom")
            t.set_path_effects([pe.Stroke(linewidth=2.0, foreground="black"), pe.Normal()])
            rows.append(dict(idx=idx, slide=fname, region=b.region, x0=b.x0, x1=b.x1, y0=b.y0, y1=b.y1,
                             selected=on))
        lo, hi = cutoffs.get(idx, (float("nan"), float("nan")))
        n_ex = len(boxes) - len(sel)
        count = f"{len(sel)} selected, {n_ex} excluded (grey)" if n_ex else f"{len(boxes)} regions"
        ax.set_title(f"{slide_label(fname)} | {count} | cut-off {lo:g} / {hi:g}\n{fname}",
                     fontsize=fontsize + 2)
        ax.set_axis_off()
    png_path = os.path.join(str(out_dir), filename)
    fig.savefig(png_path, dpi=dpi)
    print(f"box map: {png_path}")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return png_path, pd.DataFrame(rows, columns=["idx", "slide", "region", "x0", "x1", "y0", "y1", "selected"])
