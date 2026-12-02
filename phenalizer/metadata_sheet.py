"""The live metadata.csv: written by notebook 01, cut into per-TMA worksheets, filled worksheets merged back.

``<root_path>/metadata.csv`` (the master) is the only metadata file, from the moment of extraction on:

a) Notebook 01 (``tissue_extraction.metadata_csv: true``; ``update_master``) creates it: one row per extracted
   region of every slide (from the ``<slide>_region_offsets.csv`` files), columns qptiff_file, region,
   unique_region (a help for finding the region; 03.1 makes its own) and the MANAGED_COLUMNS (tissue_type,
   seg_model, region_type), empty, or with settings.yaml's metadata section: its columns too, seg_model = the
   round-1 segmenter ID (new_rows) in every row, and metadata_columns.txt (the column dictionary). Next to it:
   ``metadata_origin.json`` (01 made this file; its separator and encoding) and ``metadata_regions.csv``
   (every region's box on the slide: unique_region, x, y, w, h).
   A later 01 run adds new regions and missing managed columns, empty; a filled value or a row is never changed
   or removed. 01 maintains only a master it created (origin file); a hand-made metadata.csv is never touched:
   01 then only lists the regions it lacks.
   Renumbering guard: a region whose number now belongs to another box (a re-extraction with other numbers)
   stops 01, prepare and the merge; nothing is merged.
b) ``annotation_trial.sh prepare <TMA>``: ``download/<TMA>_metadata.csv`` = the slide's rows of the master,
   a copy to view and fill in.
c) ``annotation_trial.sh copy-uploads <TMA>``: a filled ``upload/<TMA>_metadata.csv`` is checked and merged:
   empty cells filled, new columns and regions added, a filled value NEVER overwritten (a different value is a
   conflict: master kept, exit 1).
Every write of the master: under a lock (``metadata.csv.lock``), refused if the file changed since it was read
(someone saved it meanwhile) or is open in Excel on the same file system (``~$metadata.csv``), backed up first
(``metadata.csv.bak_<YYYYMMDD-HHMM>``), reported (``metadata_merge_<TMA or 01>_<stamp>.csv``), written with the
master's own separator and encoding. Only 01 and copy-uploads write the master; 03.1, 03.2 and
tools/remap_metadata.py read it.

All tables are handled as text, so values come back exactly as they were written. ``qptiff_file`` + ``region``
(as a number: "7" = "007") are the key, as in phenalizer.metadata.read_metadata.
"""
import contextlib
import datetime
import glob
import json
import os
import re
import shutil
import textwrap

import pandas as pd

from phenalizer import metadata as md
from phenalizer.metadata import MANAGED_COLUMNS

DEFAULT_COLUMNS = list(MANAGED_COLUMNS)
LEGACY_COLUMNS = {"seg_category": "seg_model"}   # renamed 2026-12-01; an empty old column is dropped
DICTIONARY_NAME = "metadata_columns.txt"         # the settings' metadata section, written next to metadata.csv
KEY_COLUMNS = ["qptiff_file", "region", "unique_region", "tma"]
DERIVED = ("unique_region", "tma")       # made from the keys: never added to the master, never merged
ALLOWED = {"region_type": ("data", "control", "excluded")}   # without a metadata section; empty is allowed too
OFFSETS_SUFFIX = "_region_offsets.csv"
MASTER_NAME = "metadata.csv"
ORIGIN_NAME = "metadata_origin.json"
REGIONS_NAME = "metadata_regions.csv"
LEGACY_TEMPLATE = "metadata_template.csv"       # written by 01 until 2026-12-01; values in it are taken over
BOX = ["x", "y", "w", "h"]
REPORT_COLUMNS = ["unique_region", "column", "action", "master_value", "upload_value"]


class SheetError(ValueError):
    """A metadata file that cannot be used as it is (nothing was written)."""


def load_settings(path):
    """Settings of ``path`` for the command-line tools (None without a path: no metadata checks)."""
    if not path:
        return None
    os.environ["PHENALIZER_SETTINGS"] = os.path.abspath(path)   # phenalizer.settings loads it on import
    from phenalizer.settings import Settings

    return Settings(path)


# ------------------------------------------------------------------------------------------ regions
def tma_of(stem):
    m = re.search(r"_(TMA\d+)_", stem + "_")
    return m.group(1) if m else ""


def template(offsets_paths, columns=DEFAULT_COLUMNS, only=None):
    """One row per region of every offsets file (qptiff_file, region, unique_region, tma, empty ``columns``);
    ``only``: keep slides whose tma (e.g. "TMA5") is in it."""
    rows = []
    for path in offsets_paths:
        stem = os.path.basename(path)[: -len(OFFSETS_SUFFIX)]
        tma = tma_of(stem)
        if only and tma not in only:
            continue
        df = pd.read_csv(path)
        for name in df["region"].astype(str):
            m = re.fullmatch(re.escape(stem) + r"_reg(\d+)", name)
            if not m:
                raise ValueError(f"{path}: region {name!r} does not start with {stem}_reg")
            rows.append({"qptiff_file": stem, "region": int(m.group(1)), "unique_region": name, "tma": tma})
    if not rows:
        raise ValueError("no regions found" + (f" for {only}" if only else ""))
    out = pd.DataFrame(rows)
    if out["unique_region"].duplicated().any():
        raise ValueError(f"duplicate regions: {out.loc[out.unique_region.duplicated(), 'unique_region'].tolist()}")
    clash = [c for c in columns if c in out.columns]
    if clash:
        raise ValueError(f"metadata columns clash with the key columns: {clash}")
    for c in columns:
        out[c] = ""
    tma_num = pd.to_numeric(out["tma"].str.replace("TMA", "", regex=False), errors="coerce")
    out = out.assign(_t=tma_num).sort_values(["_t", "qptiff_file", "region"]).drop(columns="_t")
    return out.reset_index(drop=True)


def offsets_files(*folders):
    """``<slide>_region_offsets.csv`` of the given folders; a slide in several folders: the first one wins."""
    seen, paths = set(), []
    for d in folders:
        if d is None or not os.path.isdir(d):
            continue
        for p in sorted(glob.glob(os.path.join(glob.escape(str(d)), "*" + OFFSETS_SUFFIX))):
            if os.path.basename(p) not in seen:
                seen.add(os.path.basename(p))
                paths.append(p)
    return paths


def boxes(offsets_paths):
    """unique_region, x, y, w, h of every region in the offsets files."""
    t = pd.concat([pd.read_csv(p)[["region"] + BOX] for p in offsets_paths], ignore_index=True)
    return t.rename(columns={"region": "unique_region"}).astype({c: int for c in BOX})


def renumbered(root, offsets_paths):
    """Regions whose number now has another box than recorded in <root>/metadata_regions.csv:
    [(unique_region, recorded box, box now)]. Empty if nothing is recorded (hand-made master)."""
    side = os.path.join(root, REGIONS_NAME)
    if not os.path.exists(side) or not offsets_paths:
        return []
    old = pd.read_csv(side).set_index("unique_region")
    now = boxes(offsets_paths).set_index("unique_region")
    both = old.index.intersection(now.index)
    return [(r, tuple(int(v) for v in old.loc[r, BOX]), tuple(int(v) for v in now.loc[r, BOX]))
            for r in both if tuple(old.loc[r, BOX]) != tuple(now.loc[r, BOX])]


def _stop_if_renumbered(root, offsets_paths):
    moved = renumbered(root, offsets_paths)
    if moved:
        lines = "\n".join(f"  {r}: recorded x,y,w,h {a}, now {b}" for r, a, b in moved[:20])
        raise SheetError(
            f"{len(moved)} region(s) have the same number as in metadata.csv but another place on the slide "
            f"({os.path.join(root, REGIONS_NAME)}), so their metadata rows would describe other punches:\n{lines}\n"
            "Nothing merged. The slide was extracted again with other numbers: renumber the rows of metadata.csv "
            "by hand (old -> new from the compare tables), then update metadata_regions.csv.")


# ------------------------------------------------------------------------------------------ reading
def read_sheet(path):
    """A worksheet or metadata.csv as text: (table, separator, encoding).

    Comma or semicolon (the one that gives qptiff_file and region), UTF-8 (with or without BOM) or, failing
    that, cp1252 (Excel's plain "CSV" on Windows). Column names stripped; Excel's empty 'Unnamed: n' columns
    dropped when they are empty."""
    last = None
    for enc in ("utf-8-sig", "cp1252"):
        for sep in (",", ";"):
            try:
                df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding=enc)
            except UnicodeDecodeError as e:
                last = e
                break
            except pd.errors.ParserError as e:
                last = e
                continue
            df.columns = pd.Index(df.columns).astype(str).str.replace("﻿", "", regex=False).str.strip()
            if {"qptiff_file", "region"}.issubset(df.columns):
                unnamed = [c for c in df.columns if (re.fullmatch(r"Unnamed:\s*\d+", c) or c == "")
                           and (df[c].str.strip() == "").all()]
                df = df.drop(columns=unnamed)
                if df.columns.duplicated().any():
                    raise SheetError(f"{path}: duplicate column names {df.columns[df.columns.duplicated()].tolist()}")
                with open(path, "rb") as fh:
                    bom = enc == "utf-8-sig" and fh.read(3) == b"\xef\xbb\xbf"
                return df, sep, ("utf-8-sig" if bom else "utf-8" if enc == "utf-8-sig" else enc)
    raise SheetError(f"{path}: no qptiff_file and region columns (comma or semicolon separated){f' ({last})' if last else ''}")


def _keys(df):
    """unique_region of every row, from qptiff_file + region (as a number)."""
    q = df["qptiff_file"].astype(str).str.strip()
    r = pd.to_numeric(df["region"].astype(str).str.strip(), errors="coerce")
    if r.isna().any():
        raise SheetError(f"non-numeric region values: {df.loc[r.isna(), 'region'].tolist()[:5]}")
    return [f"{a}_reg{int(b):03d}" for a, b in zip(q, r)]


def _origin(root):
    p = os.path.join(root, ORIGIN_NAME)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def drop_legacy(df, where):
    """Drop renamed columns (seg_category -> seg_model) when they are empty; stop when one holds values."""
    for old, new in LEGACY_COLUMNS.items():
        if old in df.columns:
            filled = df[old].astype(str).str.strip() != ""
            if filled.any():
                raise SheetError(f"{where}: column {old} has values ({df.loc[filled, old].unique().tolist()[:5]}), but it "
                                 f"was renamed to {new} (a segmenter ID, e.g. mesmer_v1): move the values by hand, then "
                                 f"delete the {old} column")
            df = df.drop(columns=[old])
    return df


def _settings_columns(settings):
    """(columns, {column: value for every row}) from the settings' metadata section; managed columns first."""
    spec = md.metadata_spec(settings)
    cols = DEFAULT_COLUMNS + [c for c in spec if c not in DEFAULT_COLUMNS]
    return cols, {c: sp["new_rows"] for c, sp in spec.items() if sp.get("new_rows")}


def dictionary_text(settings):
    """metadata_columns.txt: what goes into each column (from the settings' metadata section)."""
    spec = md.metadata_spec(settings)
    lines = [f"metadata.csv columns of this project (settings.yaml: {settings.path}, section metadata)",
             f"Written {datetime.date.today().isoformat()} by notebook 01 (phenalizer/metadata_sheet.py).",
             "",
             "qptiff_file, region   the key: slide and region number (do not change)",
             "unique_region         a help for finding the region (<slide>_regNNN); not used for joining",
             "Values must match an allowed value exactly (case and spaces count). Empty = not filled in yet.",
             ""]
    for col, sp in spec.items():
        lines.append(col)
        if sp["description"]:
            lines += textwrap.wrap(sp["description"], 110, initial_indent="  what:          ",
                                   subsequent_indent=" " * 17)
        lines.append("  allowed:       " + ("free text" if sp["allowed"] is None else " | ".join(sp["allowed"])))
        if sp.get("example"):
            lines.append(f"  example:       {sp['example']}")
        if sp.get("new_rows"):
            lines.append(f"  written by 01: {sp['new_rows']} (into every row; change it per region when needed)")
        if sp["required_before"]:
            lines.append(f"  needed before: {sp['required_before']}")
        if sp["read_by"]:
            lines.append(f"  read by:       {', '.join(sp['read_by'])}")
        lines.append("")
    return "\n".join(lines)


def write_dictionary(root, settings):
    """<root>/metadata_columns.txt from the settings' metadata section (only if it changed). Path or None."""
    if not md.metadata_spec(settings):
        return None
    path = os.path.join(root, DICTIONARY_NAME)
    text = dictionary_text(settings)
    body = lambda t: t.split("\n", 2)[2] if t.count("\n") >= 2 else t      # without the date line
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            if body(f.read()) == body(text):
                return path
    with open(path + ".part", "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(path + ".part", path)
    return path


def check(path, settings=None, partial=False):
    """Problems of a filled worksheet or metadata.csv (empty list = fine):
    region not a plain whole number (e.g. "7.0" or a date after Excel), values outside ALLOWED (or, with
    ``settings`` that have a metadata section, everything phenalizer.metadata.validation_problems finds), a
    renamed column with values (seg_category), unique_region
    not qptiff_file + _reg + region, regions listed twice; for a metadata.csv made by 01: a separator or encoding
    other than the one 01 wrote (saved by Excel in another format)."""
    try:
        raw, sep, enc = read_sheet(path)
    except SheetError as e:
        return [str(e)]
    problems = [f"row {i + 2}: region {v!r} is not a plain whole number"
                for i, v in enumerate(raw["region"]) if not re.fullmatch(r"\s*\d+\s*", v)]
    if problems:
        return problems
    keys = _keys(raw)
    names = raw["unique_region"].str.strip() if "unique_region" in raw.columns else pd.Series([""] * len(raw))
    spec = md.metadata_spec(settings)
    for col, allowed in ALLOWED.items():
        if col in raw.columns and col not in spec:
            for i in raw.index[~raw[col].str.strip().isin(("",) + allowed)]:
                problems.append(f"{names[i] or keys[i]}: {col} = {raw.at[i, col]!r} (allowed: {', '.join(allowed)} or empty)")
    problems += [f"row {i + 2}: unique_region {g!r} is not qptiff_file + _reg + region ({k!r})"
                 for i, (g, k) in enumerate(zip(names, keys)) if g and g != k]
    dup = pd.Series(keys)[pd.Series(keys).duplicated()].tolist()
    if dup:
        problems.append(f"regions listed twice: {dup[:5]}")
    org = _origin(os.path.dirname(os.path.abspath(path))) if os.path.basename(path) == MASTER_NAME else None
    if org and (org.get("sep"), org.get("encoding")) != (sep, enc):
        problems.append(f"saved as separator {sep!r}, encoding {enc} (01 wrote {org.get('sep')!r}, "
                        f"{org.get('encoding')}): saved by Excel in another format? It is kept as it is now.")
    try:
        raw = drop_legacy(raw, path)
    except SheetError as e:
        problems.append(str(e))
    problems += md.validation_problems(raw, settings, partial=partial)
    return problems


# ------------------------------------------------------------------------------------------ worksheet
def slide_of(crops, tag):
    """The one slide whose offsets file name contains _<tag>_ (e.g. TMA5; TMA1 does not match TMA10)."""
    hits = sorted(glob.glob(os.path.join(glob.escape(str(crops)), f"*_{glob.escape(tag)}_*{OFFSETS_SUFFIX}")))
    if len(hits) != 1:
        raise SheetError(f"{len(hits)} offsets files match *_{tag}_*{OFFSETS_SUFFIX} in {crops}: {hits}")
    return os.path.basename(hits[0])[: -len(OFFSETS_SUFFIX)]


def worksheet(stem, offsets_path, master, columns=DEFAULT_COLUMNS):
    """The slide's rows of the master for the annotator: (table, note). A copy: the master stays the master.

    Regions of the slide (offsets) that the master lacks are added with empty values, managed columns the master
    lacks are added empty. Columns: qptiff_file, region, unique_region, then the master's metadata columns."""
    if not os.path.exists(master):
        raise SheetError(f"no {master}: notebook 01 with tissue_extraction.metadata_csv: true writes it "
                         "(or bash tools/hpc/annotation_trial.sh metadata)")
    _stop_if_renumbered(os.path.dirname(os.path.abspath(master)), [offsets_path])
    regions = template([offsets_path], columns)
    regions = regions[regions.qptiff_file == stem].astype(str)
    src = drop_legacy(read_sheet(master)[0], master)
    src = src.assign(qptiff_file=src["qptiff_file"].str.strip())
    rows = src[src.qptiff_file == stem].copy()
    rows["unique_region"] = _keys(rows) if len(rows) else []
    if rows["unique_region"].duplicated().any():
        raise SheetError(f"{master}: regions listed twice: {rows.loc[rows.unique_region.duplicated(), 'unique_region'].tolist()[:5]}")
    meta_cols = [c for c in src.columns if c not in KEY_COLUMNS] + [c for c in columns if c not in src.columns]
    missing = regions[~regions.unique_region.isin(rows.unique_region)]
    out = pd.concat([rows, missing[["qptiff_file", "region", "unique_region"]]], ignore_index=True)
    for c in meta_cols:
        out[c] = out[c].fillna("") if c in out.columns else ""
    out = out[["qptiff_file", "region", "unique_region"] + meta_cols]
    out = out.assign(_r=pd.to_numeric(out.region)).sort_values("_r").drop(columns="_r").reset_index(drop=True)
    other = sorted(set(rows.unique_region) - set(regions.unique_region))
    note = f"{len(out)} regions from {os.path.basename(master)}" + (f", {len(missing)} not in it yet (added empty)" if len(missing) else "")
    if other:
        note += f"; {len(other)} rows of the master are not in the offsets (kept): {other[:5]}"
    return out, note


def write(df, out, force=False, sep=",", encoding="utf-8"):
    """Write a worksheet or a one-off copy (atomically). Never a file called metadata.csv: the master is written
    by update_master and merge_upload only."""
    if os.path.basename(out).lower() == MASTER_NAME:
        raise ValueError("refusing to write metadata.csv here: the master is written by notebook 01 and copy-uploads")
    if os.path.exists(out) and not force:
        raise FileExistsError(f"{out} exists (--force replaces it)")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    df.to_csv(out + ".part", index=False, sep=sep, encoding=encoding)
    os.replace(out + ".part", out)


# ------------------------------------------------------------------------------------------ merge
def merge(base, sheet):
    """Merge ``sheet`` into ``base`` (both text tables with qptiff_file + region): (merged, report).

    Empty cells of base are filled from sheet, sheet columns base lacks are added (except unique_region/tma),
    sheet regions base lacks are added as new rows. A value already in base is never overwritten: a different
    sheet value is a 'conflict' in the report. Report rows: unique_region, column, action
    (filled | conflict | added_column | added_row), master_value, upload_value."""
    for name, t in (("master", base), ("worksheet", sheet)):
        k = pd.Series(_keys(t)) if len(t) else pd.Series([], dtype=str)
        if k.duplicated().any():
            raise SheetError(f"{name}: regions listed twice: {k[k.duplicated()].tolist()[:5]}")
    out = base.copy().reset_index(drop=True)
    kb = _keys(out) if len(out) else []
    pos = {k: i for i, k in enumerate(kb)}
    report = []
    cols = [c for c in sheet.columns if c not in ("qptiff_file", "region") and not (c in DERIVED and c not in out.columns)]
    for c in cols:
        if c not in out.columns:
            out[c] = ""
            report.append(dict(unique_region="", column=c, action="added_column", master_value="", upload_value=""))
    new_rows = []
    for k, (_, r) in zip(_keys(sheet), sheet.iterrows()):
        if k not in pos:
            row = {c: "" for c in out.columns}
            row.update(qptiff_file=str(r["qptiff_file"]).strip(), region=str(int(str(r["region"]).strip())))
            if "unique_region" in out.columns:
                row["unique_region"] = k
            if "tma" in out.columns:
                row["tma"] = tma_of(row["qptiff_file"])
            new_rows.append(row)
            pos[k] = len(out) + len(new_rows) - 1
            report.append(dict(unique_region=k, column="", action="added_row", master_value="", upload_value=""))
    if new_rows:
        out = pd.concat([out, pd.DataFrame(new_rows, columns=out.columns)], ignore_index=True)
    for k, (_, r) in zip(_keys(sheet), sheet.iterrows()):
        i = pos[k]
        for c in cols:
            if c in DERIVED:
                continue
            s, b = str(r[c]).strip(), str(out.at[i, c]).strip()
            if s == "" or s == b:
                continue
            if b == "":
                out.at[i, c] = s
                report.append(dict(unique_region=k, column=c, action="filled", master_value="", upload_value=s))
            else:
                report.append(dict(unique_region=k, column=c, action="conflict", master_value=b, upload_value=s))
    return out, pd.DataFrame(report, columns=REPORT_COLUMNS)


@contextlib.contextmanager
def _master_lock(master):
    """Exclusive lock (metadata.csv.lock) for one writer at a time (01, copy-uploads); stops if busy."""
    import fcntl

    folder = os.path.dirname(os.path.abspath(master))
    if os.path.exists(os.path.join(folder, "~$" + os.path.basename(master))):
        raise SheetError(f"{master} is open in Excel (~${os.path.basename(master)} exists): close it first")
    fh = open(master + ".lock", "w")
    try:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise SheetError(f"{master} is being written by another job ({master}.lock): try again when it is done")
        yield
    finally:
        fh.close()


def _stat(path):
    st = os.stat(path)
    return (st.st_mtime_ns, st.st_size)


def _write_master(master, table, sep, enc, stamp, seen):
    """Write ``table`` as the master: .part, read back, refuse if the master changed since it was read
    (``seen`` = its (mtime, size) then; None for a new master), back it up, replace. Returns the backup path."""
    part = master + ".part"
    table.to_csv(part, index=False, sep=sep, encoding=enc)
    try:
        back, _, _ = read_sheet(part)
        if back.shape != table.shape or _keys(back) != _keys(table):
            raise SheetError("the written master does not read back as the merged table")
        now = _stat(master) if os.path.exists(master) else None
        if now != seen:
            raise SheetError(f"{master} was changed by someone else while this ran (saved by hand?): nothing "
                             "written; run again")
    except Exception:
        os.remove(part)
        raise
    backup = None
    if seen is not None:
        backup = _free(f"{master}.bak_{stamp}")
        shutil.copy2(master, backup)
    os.replace(part, master)
    return backup


def _report(folder, tag, stamp, report, source):
    path = _free(os.path.join(folder, f"metadata_merge_{tag}_{stamp}.csv"))
    report = report.copy()
    report.insert(0, "source", source)
    report.to_csv(path, index=False)
    return path


def _counts(report):
    n = report.action.value_counts()
    return dict(filled=int(n.get("filled", 0)), conflicts=int(n.get("conflict", 0)),
                added_columns=int(n.get("added_column", 0)), added_rows=int(n.get("added_row", 0)))


def update_master(root, offsets_paths, columns=None, now=None, settings=None):
    """Notebook 01's step: create or update <root>/metadata.csv from the region offsets. Returns a dict with
    ``note`` (one line to print) and what was written (master_written, backup, report, missing).

    * no metadata.csv: written (one row per region, the managed columns empty), with metadata_origin.json and
      metadata_regions.csv; values of an old metadata_template.csv are taken over;
    * metadata.csv made by 01 (origin file): new regions and missing managed columns added, empty;
    * hand-made metadata.csv (no origin file): nothing written; ``missing`` lists the regions it lacks.
    A region with the same number but another box than recorded stops (SheetError), as does a lost master.

    ``settings`` with a metadata section: its columns are added too, every empty cell of a column with a new_rows
    value (seg_model: the round-1 segmenter ID) gets that value (a filled one is never changed), a renamed empty
    column (seg_category) is dropped, values that break the section are listed as warnings, and
    metadata_columns.txt is written next to metadata.csv (``dictionary`` in the result)."""
    master = os.path.join(root, MASTER_NAME)
    scols, fill = _settings_columns(settings)
    columns = columns or scols
    origin_path, side = os.path.join(root, ORIGIN_NAME), os.path.join(root, REGIONS_NAME)
    if not offsets_paths:
        raise SheetError("no <slide>_region_offsets.csv (region_map: true writes them)")
    new = template(offsets_paths, columns)
    now = now or datetime.datetime.now()
    stamp = now.strftime("%Y%m%d-%H%M")
    res = dict(master_written=False, backup=None, report=None, missing=[], warnings=[],
               dictionary=write_dictionary(root, settings))
    org = _origin(root)
    if os.path.exists(master) and org is None:
        have = set(_keys(read_sheet(master)[0]))
        res["missing"] = [r for r in new.unique_region if r not in have]
        res["note"] = (f"{master} was not made by notebook 01 (no {ORIGIN_NAME}): not touched. "
                       + (f"{len(res['missing'])} extracted regions are not in it: {res['missing'][:5]}"
                          + (" ..." if len(res["missing"]) > 5 else "") if res["missing"] else "Every extracted region is in it."))
        return res
    if org is not None and not os.path.exists(master):
        raise SheetError(f"{origin_path} says notebook 01 made {master}, but it is gone: restore it from its newest "
                         f"{MASTER_NAME}.bak_* (or delete {ORIGIN_NAME} and {REGIONS_NAME} to start a new one)")
    _stop_if_renumbered(root, offsets_paths)
    with _master_lock(master):
        if not os.path.exists(master):
            base = new.drop(columns=["tma"])
            report = pd.DataFrame([dict(unique_region=r, column="", action="added_row", master_value="", upload_value="")
                                   for r in base.unique_region], columns=REPORT_COLUMNS)
            legacy = os.path.join(root, LEGACY_TEMPLATE)
            if os.path.exists(legacy):          # values someone typed into the old template are not lost
                old = read_sheet(legacy)[0]
                old = drop_legacy(old[[c for c in old.columns if c != "tma"]], legacy)
                base, rep2 = merge(base.astype(str), old)
                report = pd.concat([report, rep2], ignore_index=True)
                res["warnings"].append(f"{LEGACY_TEMPLATE} is no longer used: its values were taken over, delete it")
            sep, enc, seen = ",", "utf-8", None
        else:
            base, sep, enc = read_sheet(master)
            seen = _stat(master)
            gone = [c for c in LEGACY_COLUMNS if c in base.columns]
            place = {LEGACY_COLUMNS[c]: list(base.columns).index(c) for c in gone}
            base = drop_legacy(base, master)
            res["warnings"] += [f"column {c} (empty) dropped: renamed to {LEGACY_COLUMNS[c]}" for c in gone]
            if (org.get("sep"), org.get("encoding")) != (sep, enc):
                res["warnings"].append(f"{MASTER_NAME} is now separator {sep!r}, {enc} (01 wrote {org.get('sep')!r}, "
                                       f"{org.get('encoding')}); kept as it is now")
            bad = [v for v in base["region"] if not re.fullmatch(r"\s*\d+\s*", v)]
            if bad:
                res["warnings"].append(f"region values that are not plain whole numbers: {bad[:5]}")
            if "unique_region" in base.columns:
                wrong = [(g, k) for g, k in zip(base["unique_region"].str.strip(), _keys(base)) if g and g != k]
                if wrong:
                    res["warnings"].append(f"unique_region not qptiff_file + _reg + region (not used): {wrong[:3]}")
            base, report = merge(base, new[[c for c in new.columns if c != "tma"]].astype(str))
            report = report[report.action != "filled"]          # the offsets carry no values
            removed = pd.DataFrame([dict(unique_region="", column=c, action="removed_column", master_value="",
                                         upload_value="") for c in gone], columns=REPORT_COLUMNS)
            report = pd.concat([removed, report], ignore_index=True) if gone else report
            for col, i in place.items():         # the new column takes the old one's place
                if col in base.columns:
                    cols = [c for c in base.columns if c != col]
                    base = base[cols[:i] + [col] + cols[i:]]
        filled = []
        for c, v in fill.items():
            empty = base[c].astype(str).str.strip() == ""
            for k in [k for k, e in zip(_keys(base), empty) if e]:
                filled.append(dict(unique_region=k, column=c, action="filled", master_value="", upload_value=v))
            base.loc[empty, c] = v
        if filled:
            report = pd.concat([report, pd.DataFrame(filled, columns=REPORT_COLUMNS)], ignore_index=True)
        res["warnings"] += [f"against settings.yaml: {p}" for p in md.validation_problems(base, settings)[:10]]
        n = _counts(report)
        changed = n["added_rows"] or n["added_columns"] or n["filled"] or (report.action == "removed_column").any()
        if seen is None or changed:
            res["backup"] = _write_master(master, base, sep, enc, stamp, seen)
            res["master_written"] = True
        recorded = pd.read_csv(side) if os.path.exists(side) else pd.DataFrame(columns=["unique_region"] + BOX)
        cur = boxes(offsets_paths)
        regions = pd.concat([recorded, cur[~cur.unique_region.isin(recorded.unique_region)]], ignore_index=True)
        regions.to_csv(side + ".part", index=False)
        os.replace(side + ".part", side)
        with open(origin_path + ".part", "w") as f:
            json.dump(dict(made_by="notebook 01 (phenalizer.metadata_sheet.update_master)",
                           created=(org or {}).get("created", now.isoformat(timespec="seconds")),
                           sep=sep, encoding=enc), f, indent=1)
        os.replace(origin_path + ".part", origin_path)
        if res["master_written"]:
            res["report"] = _report(root, "01", stamp, report, "notebook 01 (region offsets)")
    gone = sorted(set(_keys(base)) - set(new.unique_region))
    what = ("created" if seen is None else f"{n['added_rows']} regions and {n['added_columns']} columns added"
            + (f", {n['filled']} cells filled from settings.yaml" if n["filled"] else "")
            if res["master_written"] else "unchanged")
    res["note"] = (f"{master}: {what} ({len(base)} regions)"
                   + (f"; {len(gone)} rows have no offsets row (kept): {gone[:5]}" if gone else "")
                   + "".join(f"\n  WARNING: {w}" for w in res["warnings"]))
    return res


def merge_upload(master, upload, stem, tag, offsets_path=None, now=None, settings=None):
    """Check ``upload`` (a filled worksheet of slide ``stem``) and merge it into ``master`` (backed up first).
    Nothing is written when the check fails or the slide's regions were renumbered. The master is written only
    when something changes. Returns a dict: filled, conflicts, added_columns, added_rows, backup, report,
    master_written. ``settings`` with a metadata section: the upload is validated against it first."""
    if not os.path.exists(master):
        raise SheetError(f"no {master} to merge into (notebook 01 with tissue_extraction.metadata_csv: true makes it)")
    problems = check(upload, settings, partial=True)
    if problems:
        raise SheetError(f"{upload}: not merged, fix it first:\n  " + "\n  ".join(problems))
    sheet = drop_legacy(read_sheet(upload)[0], upload)
    sheet = sheet.assign(qptiff_file=sheet["qptiff_file"].str.strip())
    other = sorted(set(sheet.qptiff_file) - {stem})
    if other:
        raise SheetError(f"{upload}: rows of other slides than {stem}: {other[:3]}; not merged")
    root = os.path.dirname(os.path.abspath(master))
    if offsets_path:
        _stop_if_renumbered(root, [offsets_path])
    now = now or datetime.datetime.now()
    stamp = now.strftime("%Y%m%d-%H%M")
    with _master_lock(master):
        base, sep, enc = read_sheet(master)
        seen = _stat(master)
        merged, report = merge(base, sheet)
        res = dict(_counts(report), backup=None, master_written=False)
        if res["filled"] or res["added_columns"] or res["added_rows"]:
            res["backup"] = _write_master(master, merged, sep, enc, stamp, seen)
            res["master_written"] = True
        res["report"] = _report(root, tag, stamp, report, os.path.basename(upload))
    return res


def _free(path):
    """``path``, or path_2, path_3 ... if it exists (two writes in the same minute)."""
    if not os.path.exists(path):
        return path
    root, ext = os.path.splitext(path) if path.endswith(".csv") else (path, "")
    i = 2
    while os.path.exists(f"{root}_{i}{ext}"):
        i += 1
    return f"{root}_{i}{ext}"
