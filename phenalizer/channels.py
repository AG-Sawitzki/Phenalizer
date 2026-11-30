"""Channel names per slide, read from each qptiff (notebook 00, tools/write_slide_channelnames.py).

The page order of a qptiff is not the same on every slide (TopGut: TMA1 and TMA2 have pages 62-95 in
another order than TMA3-10, docs/updates/2026-11-30_channel_order.md). So every slide gets its own
``<slide>_channelnames.txt`` (slide = qptiff file name without .qptiff), written next to the qptiff:
line k = the instrument's ``<Biomarker>`` of full-resolution page k of that slide, i.e. page k of its region
TIFFs. One name per page: unlike ``utils.extract_channel_names_from_qptiff`` nothing is deduplicated, and a
name that occurs twice stops with an error (a duplicate would make the page order ambiguous).

The single ``channelnames.txt`` is left as it is (still read by notebooks 01-03.1).

No SPACEc or config import here, so the module also runs outside the notebooks.
"""
import glob
import os
import re
import xml.etree.ElementTree as ET

SUFFIX = "_channelnames.txt"


class ChannelNameError(ValueError):
    pass


def slide_stem(qptiff_path):
    name = os.path.basename(str(qptiff_path))
    return name[: -len(".qptiff")] if name.lower().endswith(".qptiff") else os.path.splitext(name)[0]


def slide_channelnames_path(qptiff_path, out_dir=None):
    """``<out_dir or the qptiff's folder>/<slide>_channelnames.txt``."""
    folder = out_dir if out_dir is not None else os.path.dirname(os.path.abspath(str(qptiff_path)))
    return os.path.join(str(folder), slide_stem(qptiff_path) + SUFFIX)


def page_channel_names(qptiff_path):
    """``<Biomarker>`` of every full-resolution page (``<ImageType>FullResolution``), in page order.

    Stops if a full-resolution page has no Biomarker or a name occurs twice (spaces and case ignored).
    """
    from tifffile import TiffFile

    names = []
    with TiffFile(str(qptiff_path)) as tif:
        for page in tif.pages:
            desc = page.description
            if not desc or not desc.lstrip().startswith("<"):
                continue
            try:
                root = ET.fromstring(desc)
            except ET.ParseError:
                continue
            if (root.findtext("ImageType") or "").strip() != "FullResolution":
                continue
            name = (root.findtext("Biomarker") or "").strip()
            if not name:
                raise ChannelNameError(f"{qptiff_path}: full-resolution page {len(names)} has no <Biomarker>")
            names.append(name)
    if not names:
        raise ChannelNameError(f"{qptiff_path}: no full-resolution page with <Biomarker> (not a qptiff?)")
    keys = [re.sub(r"\s+", "", n).lower() for n in names]
    dup = sorted({n for n, k in zip(names, keys) if keys.count(k) > 1})
    if dup:
        raise ChannelNameError(f"{qptiff_path}: channel names occur more than once: {dup}")
    return names


def read_slide_channelnames(path):
    with open(path, encoding="utf-8") as f:
        return [line.rstrip("\n").strip() for line in f if line.strip()]


def write_slide_channelnames(qptiff_path, out_dir=None):
    """Write ``<slide>_channelnames.txt`` for one qptiff. Returns (path, names, status).

    status: ``written`` (new), ``unchanged`` (same content there already) or ``replaced`` (it differed:
    the old file is kept as ``<name>.before_<YYYYMMDD-HHMM>``).
    """
    import datetime

    names = page_channel_names(qptiff_path)
    path = slide_channelnames_path(qptiff_path, out_dir)
    text = "\n".join(names) + "\n"
    status = "written"
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            if f.read() == text:
                return path, names, "unchanged"
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M")
        os.replace(path, f"{path}.before_{stamp}")
        status = "replaced"
    with open(path + ".part", "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(path + ".part", path)
    return path, names, status


def write_all_slide_channelnames(data_path, out_dir=None, reference=None):
    """``<slide>_channelnames.txt`` for every ``*.qptiff`` in ``data_path``; returns a summary table.

    Columns: slide, n_channels, order (A, B, ... : slides with the same page order share a letter, A = the
    order of the most slides), same_markers (same set as order A), same_as_reference (page order equal to
    ``reference``, e.g. the single channelnames.txt; None if not given), first_diff_page, file, status.
    """
    import pandas as pd

    paths = sorted(glob.glob(os.path.join(glob.escape(str(data_path)), "*.qptiff")))
    if not paths:
        raise FileNotFoundError(f"no .qptiff files in {data_path}")
    rows = []
    for p in paths:
        path, names, status = write_slide_channelnames(p, out_dir)
        rows.append(dict(slide=slide_stem(p), names=tuple(names), file=path, status=status))
    counts = {}
    for r in rows:
        counts[r["names"]] = counts.get(r["names"], 0) + 1
    orders = sorted(counts, key=lambda k: (-counts[k], [r["names"] for r in rows].index(k)))
    letter = {k: chr(ord("A") + i) for i, k in enumerate(orders)}
    ref = tuple(reference) if reference is not None else None
    out = []
    for r in rows:
        n = r["names"]
        first = next((i for i, (a, b) in enumerate(zip(n, ref)) if a != b), None) if ref is not None else None
        if ref is not None and first is None and len(n) != len(ref):
            first = min(len(n), len(ref))
        out.append(dict(slide=r["slide"], n_channels=len(n), order=letter[n], same_markers=set(n) == set(orders[0]),
                        same_as_reference=None if ref is None else n == ref, first_diff_page=first,
                        file=r["file"], status=r["status"]))
    df = pd.DataFrame(out)
    df["first_diff_page"] = df["first_diff_page"].astype("Int64")
    return df
