"""Region TIFF (notebook 01 crop) -> pyramidal OME-TIFF for QuPath / Fiji.

The crops in ``01_tissue_extract`` are plain multi-page TIFFs without metadata (page k = k-th channel of
channelnames.txt / the qptiff, page 0 = DAPI). This module writes a copy that QuPath (Bio-Formats) and Fiji
open as one multichannel image:

* OME-XML, axes CYX (channels, not z or t), channel names from the slide's ``<slide>_channelnames.txt``
  (phenalizer.channels, notebook 00), checked against the ``<Biomarker>`` of every full-resolution qptiff page;
* channel display colours from a colour table (``read_channel_colors``; DAPI always blue, markers missing
  from the table white); display metadata only, the pixel values are unchanged;
* physical pixel size read from the source qptiff (XResolution/YResolution tag), never hard-coded;
* tiled (512 px), lossless deflate, pyramid levels (2x2 mean, the crop's own dtype: uint16, or uint8 for an 8-bit scan) as SubIFDs down to <= 512 px;
* written one channel at a time (peak memory ~ one channel plus encoder buffer);
* level 0 identical to the source crop, checked channel by channel after writing (``verify``);
* the region's offset on the slide (full-resolution qptiff px) in the OME-XML (Description and
  MapAnnotation) and in a sidecar ``<unique_region>.json``:
  ``slide_x = region_x + offset_x``, ``slide_y = region_y + offset_y``.

The source crop is only read. The output is written as ``<name>.part``, verified, then renamed; the
sidecar is written last and marks the region as done (``is_done``).
"""
import datetime
import json
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np

TILE = 512
MIN_LEVEL_SIZE = 512       # add pyramid levels while the larger side of the last level is above this
COMPRESSION = "zlib"       # deflate: lossless, read by Bio-Formats (QuPath, Fiji)
COMPRESSION_LEVEL = 6
OME_SUFFIX = ".ome.tif"


class ConversionError(RuntimeError):
    pass


# ---------------------------------------------------------------- source metadata

def region_slide_stem(unique_region):
    """``<slide stem>_regNNN`` -> ``<slide stem>`` (the qptiff file name without .qptiff)."""
    m = re.match(r"^(?P<stem>.+)_reg(?P<num>\d+)$", unique_region)
    if not m:
        raise ConversionError(f"not a region name (<slide>_regNNN): {unique_region}")
    return m.group("stem")


def qptiff_pixel_size_um(qptiff_path):
    """(x, y) pixel size in µm of the full-resolution qptiff page, from its resolution tags."""
    import tifffile
    with tifffile.TiffFile(qptiff_path) as tif:
        page = tif.series[0].pages[0]
        tags = page.tags
        if "XResolution" not in tags or "YResolution" not in tags:
            raise ConversionError(f"{qptiff_path}: no XResolution/YResolution tag")
        unit = tags["ResolutionUnit"].value if "ResolutionUnit" in tags else None
        per_unit = {tifffile.RESUNIT.CENTIMETER: 1e4, tifffile.RESUNIT.INCH: 25400.0}
        if unit not in per_unit:
            raise ConversionError(f"{qptiff_path}: ResolutionUnit {unit!r} is not cm or inch")
        sizes = []
        for key in ("XResolution", "YResolution"):
            num, den = tags[key].value
            sizes.append(per_unit[unit] * den / num)
    if not all(0.05 < s < 5 for s in sizes):
        raise ConversionError(f"{qptiff_path}: implausible pixel size {sizes} µm")
    return tuple(sizes)


def qptiff_biomarkers(qptiff_path):
    """``<Biomarker>`` of every full-resolution page of the qptiff, in page order."""
    import tifffile
    names = []
    with tifffile.TiffFile(qptiff_path) as tif:
        for page in tif.series[0].pages:
            try:
                names.append((ET.fromstring(page.description).findtext("Biomarker") or "").strip())
            except ET.ParseError:
                names.append("")
    return names


def read_channelnames(path):
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def channel_names(n_pages, channelnames_path=None, qptiff_path=None, source="check"):
    """One name per crop page.

    ``channelnames_path``: the slide's own ``<slide>_channelnames.txt`` (never one file for all slides: the
    page order differs between slides). source: ``check`` (default) = that file, and the qptiff biomarkers must be
    the same list; ``txt`` = the file only; ``qptiff`` = qptiff biomarkers only.
    """
    txt = read_channelnames(channelnames_path) if channelnames_path and source in ("check", "txt") else None
    bio = qptiff_biomarkers(qptiff_path) if qptiff_path and source in ("check", "qptiff") else None
    if source == "check":
        if txt is None or bio is None:
            raise ConversionError("source=check needs both channelnames.txt and the qptiff")
        if txt != bio:
            diff = [(i, a, b) for i, (a, b) in enumerate(zip(txt, bio)) if a != b]
            raise ConversionError(
                f"channelnames.txt ({len(txt)}) and qptiff biomarkers ({len(bio)}) differ: {diff[:10]}; "
                "choose one with --names txt|qptiff")
    names = txt if txt is not None else bio
    if names is None:
        raise ConversionError(f"no channel names for source={source}")
    if len(names) != n_pages:
        raise ConversionError(f"{len(names)} channel names but {n_pages} pages in the crop")
    if len(set(names)) != len(names):
        raise ConversionError(f"duplicate channel names: {sorted({n for n in names if names.count(n) > 1})}")
    return names


DAPI_COLOR = "0000FF"   # DAPI is always shown blue, whatever the colour table says
FALLBACK_COLOR = "FFFFFF"


def read_channel_colors(path):
    """``marker -> RRGGBB`` from a colour table (columns marker, color_rgb_hex; ``#`` lines are comments)."""
    import pandas as pd
    df = pd.read_csv(path, comment="#", dtype=str, skipinitialspace=True)
    if not {"marker", "color_rgb_hex"} <= set(df.columns):
        raise ConversionError(f"{path}: needs columns marker, color_rgb_hex")
    if df.marker.duplicated().any():
        raise ConversionError(f"{path}: duplicate markers {df.marker[df.marker.duplicated()].tolist()}")
    colors = {}
    for m, c in zip(df.marker.str.strip(), df.color_rgb_hex.str.strip().str.lstrip("#").str.upper()):
        if not re.fullmatch(r"[0-9A-F]{6}", c):
            raise ConversionError(f"{path}: {m}: colour {c!r} is not RRGGBB")
        colors[m] = c
    return colors


# Starter colours for a new colour table (ensure_channel_colors): bright, distinct, no blue (blue is DAPI's).
STARTER_PALETTE = [
    "FF0000", "00FF00", "FFFF00", "FF00FF", "00FFFF", "FF8000", "80FF00", "00FF80", "FF0080", "B060FF",
    "FFB000", "B0FF00", "00FFB0", "FF60A0", "A0FF60", "60FFA0", "FFD080", "C080FF", "80FFFF", "FF8080",
    "80FF80", "FFFF80", "FF80FF", "D0A000", "00C080", "C04000", "40C000", "C00060", "60C0C0", "C0C060",
    "A06030", "30A060", "A03060", "FFC0C0", "C0FFC0", "E0B0FF", "B0E0FF", "FFE0B0", "909090", "606060",
]
COLORS_HEADER = ("# Display colours per channel (OME-TIFFs for QuPath: tools/region_to_ome.py --colors; reuse them for\n"
                 "# marker plots). Written with starter colours when the channel names were written; adjust colours and\n"
                 "# fill the groups by hand. DAPI is always blue. Markers missing here are shown white.\n")


def starter_colors(used=()):
    """Endless stream of distinct RRGGBB starter colours, none in ``used``, never blue, white or black.

    First STARTER_PALETTE, then colours spread round the colour wheel (golden-angle steps over the hues outside
    blue, 195-265 degrees, with saturation and brightness varied in rounds), so every marker gets its own colour
    however many channels a panel has.
    """
    import colorsys
    taken = {c.upper() for c in used} | {DAPI_COLOR, FALLBACK_COLOR, "000000"}
    for c in STARTER_PALETTE:
        if c not in taken:
            taken.add(c)
            yield c
    blue_lo, blue_hi = 195.0, 265.0
    span = 360.0 - (blue_hi - blue_lo)
    levels = [(1.0, 1.0), (0.65, 1.0), (1.0, 0.75), (0.45, 0.95), (0.8, 0.6), (0.3, 0.85)]
    k = 0
    while True:
        sat, val = levels[(k // 24) % len(levels)]
        pos = (k * 137.508) % span
        hue = pos if pos < blue_lo else pos + (blue_hi - blue_lo)
        r, g, b = colorsys.hsv_to_rgb(hue / 360.0, sat, val)
        c = f"{round(r * 255):02X}{round(g * 255):02X}{round(b * 255):02X}"
        k += 1
        if c not in taken:
            taken.add(c)
            yield c


def ensure_channel_colors(path, names):
    """Make sure the colour table at ``path`` lists every marker in ``names``; never changes a line that exists.

    No file: writes one (header, ``marker,group,color_rgb_hex``; DAPI ``nuclei,0000FF``, every other marker a
    starter colour, group empty). A file: appends only the markers it lacks, each with a starter colour not
    used in it yet (starter_colors: distinct for any number of markers). Returns (created, added markers).
    """
    import csv
    import io
    names = list(dict.fromkeys(n for n in names if n))
    have, used = {}, set()
    created = not os.path.isfile(path)
    if not created:
        have = read_channel_colors(path)
        used = set(have.values())
    missing = [n for n in names if n not in have]
    if not missing:
        return created, []
    colours = starter_colors(used)
    rows = []
    for n in missing:
        if n.upper() == "DAPI":
            rows.append((n, "nuclei", DAPI_COLOR))
        else:
            rows.append((n, "", next(colours)))
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows(rows)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    if created:
        text = COLORS_HEADER + "marker,group,color_rgb_hex\n" + buf.getvalue()
    else:
        with open(path, encoding="utf-8") as f:
            old = f.read()
        text = old + ("" if old.endswith("\n") or not old else "\n") + buf.getvalue()
    with open(path + ".part", "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(path + ".part", path)
    return created, missing


def channel_colors(names, table=None):
    """One RRGGBB per channel: from the table, DAPI always blue, missing markers white. Returns (colors, missing)."""
    table = table or {}
    out, missing = [], []
    for n in names:
        if n.upper() == "DAPI":
            out.append(DAPI_COLOR)
        elif n in table:
            out.append(table[n])
        else:
            out.append(FALLBACK_COLOR)
            missing.append(n)
    return out, missing


def ome_color(rrggbb):
    """RRGGBB -> OME Channel Color (RGBA packed into a signed 32-bit int, alpha 255)."""
    v = (int(rrggbb, 16) << 8) | 0xFF
    return v - (1 << 32) if v >= 1 << 31 else v


def region_offset(offsets_csv, unique_region):
    """Row of ``<slide>_region_offsets.csv`` for this region: dict with x, y, w, h (slide px)."""
    import pandas as pd
    df = pd.read_csv(offsets_csv)
    row = df[df["region"] == unique_region]
    if len(row) != 1:
        raise ConversionError(f"{offsets_csv}: {len(row)} rows for {unique_region}")
    r = row.iloc[0]
    return {k: int(r[k]) for k in ("x", "y", "w", "h")}


def git_commit():
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        out = subprocess.run(["git", "-C", here, "describe", "--always", "--dirty", "--abbrev=10"],
                             capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or None
    except Exception:
        return None


# ---------------------------------------------------------------- writing

def level_shapes(h, w, min_size=MIN_LEVEL_SIZE):
    shapes = [(h, w)]
    while max(shapes[-1]) > min_size and min(shapes[-1]) >= 2:
        shapes.append((shapes[-1][0] // 2, shapes[-1][1] // 2))
    return shapes


def downsample2(a):
    """2x2 mean (rounded), same unsigned dtype in and out (uint8 or uint16); an odd last row/column is dropped."""
    dtype = a.dtype
    h, w = a.shape[0] // 2 * 2, a.shape[1] // 2 * 2
    a = a[:h, :w].astype(np.uint32)
    return ((a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2] + 2) // 4).astype(dtype)


def _tiles(src_tif, level, tile=TILE):
    """Tiles of every channel at pyramid ``level``, channel by channel (one page in memory)."""
    for page in src_tif.pages:
        a = page.asarray()
        for _ in range(level):
            a = downsample2(a)
        for y in range(0, a.shape[0], tile):
            for x in range(0, a.shape[1], tile):
                yield a[y:y + tile, x:x + tile]
        del a


def ome_paths(out_dir, unique_region):
    base = os.path.join(out_dir, unique_region)
    return base + OME_SUFFIX, base + ".json"


def is_done(out_dir, unique_region):
    """True if the OME-TIFF exists, its sidecar says verified, and the size matches the sidecar."""
    ome, side = ome_paths(out_dir, unique_region)
    if not (os.path.isfile(ome) and os.path.isfile(side)):
        return False
    try:
        with open(side) as f:
            meta = json.load(f)
    except (OSError, ValueError):
        return False
    return bool(meta.get("verified")) and meta.get("ome_bytes") == os.path.getsize(ome)


def convert_region(src, out_dir, qptiff_path, channelnames_path=None, offsets_csv=None,
                   names_source="check", colors_table=None, maxworkers=None, verify_pixels=True, overwrite=False, log=print):
    """Convert one region crop to ``<out_dir>/<unique_region>.ome.tif`` (+ ``.json``). Returns the sidecar dict."""
    import tifffile

    src = os.path.abspath(src)
    unique_region = os.path.splitext(os.path.basename(src))[0]
    ome, side = ome_paths(os.path.abspath(out_dir), unique_region)
    if os.path.dirname(ome) == os.path.dirname(src):
        raise ConversionError(f"output folder is the crop folder ({os.path.dirname(src)}); never write next to the crops")
    if not overwrite and (os.path.exists(ome) or os.path.exists(side)):
        raise ConversionError(f"{ome} or its sidecar exists; pass overwrite to replace")
    os.makedirs(os.path.dirname(ome), exist_ok=True)

    src_bytes = os.path.getsize(src)
    free = shutil.disk_usage(os.path.dirname(ome)).free
    if free < src_bytes:
        raise ConversionError(f"only {free / 2**30:.1f} GiB free in {os.path.dirname(ome)}, crop is {src_bytes / 2**30:.1f} GiB")

    pixel_size = qptiff_pixel_size_um(qptiff_path)
    offset = region_offset(offsets_csv, unique_region) if offsets_csv else None
    slide = region_slide_stem(unique_region)
    maxworkers = maxworkers or min(8, os.cpu_count() or 1)

    t0 = datetime.datetime.now()
    with tifffile.TiffFile(src) as s:
        pages = s.pages
        n = len(pages)
        h, w = pages[0].shape
        dtype = pages[0].dtype
        for p in pages:
            if p.shape != (h, w) or p.dtype != dtype:
                raise ConversionError(f"{src}: page {p.index} is {p.shape} {p.dtype}, page 0 is {(h, w)} {dtype}")
        if dtype not in (np.uint8, np.uint16):
            raise ConversionError(f"{src}: dtype {dtype}, expected uint16 (or uint8 for an 8-bit scan)")
        if offset and (offset["w"], offset["h"]) != (w, h):
            raise ConversionError(f"{src}: crop is {w}x{h}, offsets csv says {offset['w']}x{offset['h']}")
        names = channel_names(n, channelnames_path, qptiff_path, names_source)
        colors, no_color = channel_colors(names, colors_table)
        if colors_table is not None and no_color:
            log(f"WARNING: no colour for {no_color} in the colour table: shown white")
        shapes = level_shapes(h, w)

        desc = f"{unique_region}: region of {slide}.qptiff, converted from {os.path.basename(src)}."
        annot = {"unique_region": unique_region, "slide": slide, "source_crop": os.path.basename(src)}
        if offset:
            desc += (f" Slide offset x={offset['x']} y={offset['y']} px (full resolution):"
                     " slide_x = region_x + offset_x, slide_y = region_y + offset_y.")
            annot.update(offset_x_px=str(offset["x"]), offset_y_px=str(offset["y"]))
        metadata = {
            "axes": "CYX",
            "Name": unique_region,
            "Description": desc,
            "Channel": {"Name": names, "Color": [ome_color(c) for c in colors]},
            "PhysicalSizeX": pixel_size[0], "PhysicalSizeXUnit": "µm",
            "PhysicalSizeY": pixel_size[1], "PhysicalSizeYUnit": "µm",
            "MapAnnotation": annot,
        }
        opts = dict(tile=(TILE, TILE), compression=COMPRESSION, compressionargs={"level": COMPRESSION_LEVEL},
                    photometric="minisblack", resolutionunit="CENTIMETER", maxworkers=maxworkers, dtype=dtype)
        part = ome + ".part"
        log(f"{unique_region}: {n} ch, {w}x{h} px, {pixel_size[0]:.4f} µm, levels {[s[::-1] for s in shapes]}")
        try:
            # ome=True: the .part name hides the .ome.tif suffix that tifffile looks for
            with tifffile.TiffWriter(part, bigtiff=True, ome=True) as wr:
                for lev, shp in enumerate(shapes):
                    f = 2 ** lev
                    kw = dict(subifds=len(shapes) - 1, metadata=metadata) if lev == 0 else dict(subfiletype=1, metadata=None)
                    wr.write(_tiles(s, lev), shape=(n,) + shp,
                             resolution=(1e4 / (pixel_size[0] * f), 1e4 / (pixel_size[1] * f)), **kw, **opts)
                    log(f"  level {lev} ({shp[1]}x{shp[0]}) written")
        except BaseException:
            if os.path.exists(part):
                os.remove(part)
            raise

    verified = False
    if verify_pixels:
        try:
            verify(src, part, names, pixel_size, shapes, colors=colors, log=log)
        except BaseException:
            os.remove(part)
            raise
        verified = True
    os.replace(part, ome)

    meta = {
        "unique_region": unique_region,
        "slide": slide,
        "ome_file": os.path.basename(ome),
        "ome_bytes": os.path.getsize(ome),
        "source_crop": src,
        "source_bytes": src_bytes,
        "source_mtime": datetime.datetime.fromtimestamp(os.path.getmtime(src)).isoformat(timespec="seconds"),
        "qptiff": os.path.abspath(qptiff_path),
        "offset_px": offset,  # x, y = top-left of the region on the full-resolution qptiff; w, h = size
        "coordinates": "slide_x = region_x + offset_px.x; slide_y = region_y + offset_px.y (full-resolution px)",
        "pixel_size_um": list(pixel_size),
        "width": w, "height": h,
        "channels": names,
        "channel_colors_rgb_hex": colors,
        "levels": [list(s[::-1]) for s in shapes],
        "tile": TILE,
        "compression": f"{COMPRESSION} level {COMPRESSION_LEVEL}",
        "verified": verified,
        "converter": f"phenalizer.ome {git_commit() or 'unknown'}, tifffile {tifffile.__version__}",
        "created": t0.isoformat(timespec="seconds"),
        "seconds": round((datetime.datetime.now() - t0).total_seconds(), 1),
    }
    with open(side + ".part", "w") as f:
        json.dump(meta, f, indent=1)
    os.replace(side + ".part", side)
    log(f"  done: {meta['ome_bytes'] / 2**20:.0f} MiB ({meta['ome_bytes'] / src_bytes:.2f} x crop), {meta['seconds']} s")
    return meta


def verify(src, ome, names, pixel_size, shapes, colors=None, log=print):
    """Level 0 of ``ome`` equals the crop page by page; OME axes, names, pixel size and levels as written."""
    import tifffile
    with tifffile.TiffFile(src) as s, tifffile.TiffFile(ome) as o:
        if not o.is_ome:
            raise ConversionError(f"{ome}: not read as OME-TIFF")
        ser = o.series[0]
        if ser.axes != "CYX" or ser.shape != (len(s.pages),) + shapes[0]:
            raise ConversionError(f"{ome}: series {ser.axes} {ser.shape}")
        got = [lv.shape[1:] for lv in ser.levels]
        if got != shapes:
            raise ConversionError(f"{ome}: levels {got}, expected {shapes}")
        root = ET.fromstring(o.ome_metadata)
        ns = {"ome": root.tag.split("}")[0].strip("{")}
        px = root.find(".//ome:Pixels", ns)
        if abs(float(px.get("PhysicalSizeX")) - pixel_size[0]) > 1e-9 or abs(float(px.get("PhysicalSizeY")) - pixel_size[1]) > 1e-9:
            raise ConversionError(f"{ome}: pixel size {px.get('PhysicalSizeX')} {px.get('PhysicalSizeY')}")
        got_names = [c.get("Name") for c in px.findall("ome:Channel", ns)]
        if got_names != names:
            raise ConversionError(f"{ome}: channel names differ from the ones written")
        if colors is not None:
            got = [int(c.get("Color")) for c in px.findall("ome:Channel", ns)]
            if got != [ome_color(c) for c in colors]:
                raise ConversionError(f"{ome}: channel colours differ from the ones written")
        for c, page in enumerate(s.pages):
            if not np.array_equal(ser.levels[0].pages[c].asarray(), page.asarray()):
                raise ConversionError(f"{ome}: channel {c} ({names[c]}) differs from the crop")
    log(f"  verified: {len(names)} channels identical to the crop, metadata as written")


# ---------------------------------------------------------------- display ranges for QuPath

DISPLAY_SUFFIX = ".display.json"
DISPLAY_LOW_PERCENTILE = 10.0
DISPLAY_HIGH_PERCENTILE = 99.95


def display_path(out_dir, unique_region):
    return os.path.join(out_dir, unique_region + DISPLAY_SUFFIX)


def channel_display_ranges(tif_path, names=None, low=DISPLAY_LOW_PERCENTILE, high=DISPLAY_HIGH_PERCENTILE, step=1):
    """Display range per channel = (``low``, ``high``) percentile of the full-resolution pixels.

    ``tif_path``: a region crop (page k = channel k) or a region OME-TIFF (level 0 of series 0). ``step`` > 1
    reads every step-th row and column (faster; the 99.95th percentile is then less exact). Display only: the
    pixel values are not changed. Returns a dict (written by ``write_display_ranges``).
    """
    import tifffile
    with tifffile.TiffFile(tif_path) as tf:
        pages = tf.series[0].pages if tf.is_ome else tf.pages
        n = len(pages)
        if names is not None and len(names) != n:
            raise ConversionError(f"{tif_path}: {n} channels, {len(names)} names")
        ch = []
        for k in range(n):
            a = pages[k].asarray()[::step, ::step]
            lo, hi = np.percentile(a, [low, high])
            if hi <= lo:                      # a flat channel: keep a non-empty range
                hi = lo + 1
            ch.append({"index": k, "name": names[k] if names else f"C{k + 1}",
                       "min": float(lo), "max": float(hi), "dtype_max": float(np.iinfo(a.dtype).max) if a.dtype.kind in "ui" else None})
    return {"source": os.path.abspath(tif_path), "low_percentile": float(low), "high_percentile": float(high),
            "step": int(step), "channels": ch,
            "note": "QuPath display range per channel (display only); applied by tools/qupath/create_projects.groovy "
                    "to new images and by tools/qupath/apply_display_ranges.groovy to existing ones"}


def write_display_ranges(out_dir, unique_region, ranges):
    path = display_path(out_dir, unique_region)
    with open(path + ".part", "w") as f:
        json.dump({"unique_region": unique_region, **ranges}, f, indent=1)
    os.replace(path + ".part", path)
    return path
