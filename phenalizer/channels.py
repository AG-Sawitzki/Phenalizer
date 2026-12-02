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


# ------------------------------------------------------------------ per-region lookup and the project order
# Every notebook and tool takes the channel names of a region from its slide's <slide>_channelnames.txt in
# data_path (written by notebook 00). The single channelnames.txt is not read by the pipeline any more.

# also <slide>_regNNN__<seg_model>_features.csv (segmentation file names since 2026-12-02, phenalizer/segstate.py)
REGION_RE = re.compile(r"^(?P<slide>.+?)_reg(?P<num>\d+)(?:__[^/]+?)?(?:_features\.csv|\.ome\.tif|\.tif|\.tiff)?$")


def region_slide(name):
    """Slide stem of a region: ``<slide>_regNNN`` (also a .tif, .ome.tif or _features.csv file name or path)."""
    base = os.path.basename(str(name))
    m = REGION_RE.match(base)
    if not m:
        raise ChannelNameError(f"not a region name (<slide>_regNNN): {base}")
    return m.group("slide")


def slide_file(data_path, slide):
    return os.path.join(str(data_path), slide + SUFFIX)


def slide_channels(data_path, slide):
    """Channel names of a slide (line k = page k), from ``<data_path>/<slide>_channelnames.txt``."""
    path = slide_file(data_path, slide)
    if not os.path.isfile(path):
        raise ChannelNameError(
            f"no channel file for slide {slide!r}: {path}\n"
            "Write the per-slide channel files first: notebook 00 (per-slide cell) or "
            f"python tools/write_slide_channelnames.py --qptiff-dir {data_path}")
    names = read_slide_channelnames(path)
    keys = [re.sub(r"\s+", "", n).lower() for n in names]
    if len(set(keys)) != len(keys):
        raise ChannelNameError(f"{path}: a channel name occurs more than once")
    return names


def region_channels_file(data_path, region):
    """Path of the channel file of ``region`` (a unique_region or region TIFF name); stops if it is missing."""
    slide_channels(data_path, region_slide(region))          # checks that it exists and is valid
    return slide_file(data_path, region_slide(region))


def region_channels(data_path, region):
    """Channel names of the slide ``region`` comes from (line k = page k of the region TIFF)."""
    return slide_channels(data_path, region_slide(region))


def pages_of(names, wanted, where=""):
    """Page index of every name in ``wanted`` within ``names`` (one slide's list); stops on a missing name."""
    missing = [w for w in wanted if w not in names]
    if missing:
        raise ChannelNameError(f"{where}channels not found: {missing}")
    return [names.index(w) for w in wanted]


def _ranked(slide_names, key):
    """Groups of slides by ``key(names)``, most slides first; on a tie the group whose first slide sorts first."""
    groups = {}
    for s in sorted(slide_names):
        groups.setdefault(key(slide_names[s]), []).append(s)
    return sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[1][0]))


def check_marker_sets(slide_names):
    """All slides must have the same set of markers; a different order is fine (and reported).

    ``slide_names``: {slide: [names]}. Stops with one line per slide and marker (added or missing, compared
    with the marker set of most slides). Returns a table: slide, n_channels, order (A = the project order,
    the order of most slides), same_order_as_project.
    """
    import pandas as pd

    if not slide_names:
        raise ChannelNameError("no slides given")
    common = set(_ranked(slide_names, frozenset)[0][0])
    problems = []
    for s in sorted(slide_names):
        n = set(slide_names[s])
        if n - common:
            problems.append(f"  {s}: markers not on the other slides: {sorted(n - common)}")
        if common - n:
            problems.append(f"  {s}: markers missing on this slide: {sorted(common - n)}")
    if problems:
        raise ChannelNameError("the slides do not have the same set of markers:\n" + "\n".join(problems))
    letter = {order: chr(ord("A") + i) for i, (order, _) in enumerate(_ranked(slide_names, tuple))}
    proj = project_order(slide_names)
    return pd.DataFrame([dict(slide=s, n_channels=len(slide_names[s]), order=letter[tuple(slide_names[s])],
                              same_order_as_project=list(slide_names[s]) == proj) for s in sorted(slide_names)])


def project_order(slide_names):
    """The project's column order: the page order shared by most slides; on a tie, the order of the slide
    that sorts first by name. One slide (test_run): its own order."""
    return list(_ranked(slide_names, tuple)[0][0])


def project_channels(data_path, slides):
    """{slide: names} for ``slides`` (from their channel files), the marker-set check, and the project order."""
    names = {s: slide_channels(data_path, s) for s in sorted(set(slides))}
    table = check_marker_sets(names)
    return names, project_order(names), table


def align_channel_columns(df, order, where=""):
    """Put the channel columns of ``df`` in the project ``order``; other columns keep their place.

    The channel columns are those named in ``order``. Stops if ``df`` lacks one of them. Columns are matched by
    name only, so a table written in another slide's page order gets the same column order.
    """
    cols = list(df.columns)
    missing = [c for c in order if c not in cols]
    if missing:
        raise ChannelNameError(f"{where}channel columns missing: {missing}")
    slots = [i for i, c in enumerate(cols) if c in set(order)]
    new = list(cols)
    for i, c in zip(slots, order):
        new[i] = c
    return df[new] if new != cols else df


def check_feature_table(columns, slide_names, where=""):
    """The channel columns of a region's feature table (in table order) must be its slide's names, in page
    order (SPACEc writes them in channel_file order). Stops otherwise."""
    present = [c for c in columns if c in set(slide_names)]
    if present != list(slide_names):
        missing = [c for c in slide_names if c not in present]
        raise ChannelNameError(
            f"{where}feature-table channels are not the slide's channels in page order"
            + (f" (missing: {missing})" if missing else " (order differs: made with another channel file?)"))
