"""Metadata template, per-TMA worksheets and the merge of filled worksheets into metadata.csv.

The flow (TopGut, any project with region offsets from extractor v2):

a) Notebook 01 (``tissue_extraction.metadata_template: true``) writes ``<root_path>/metadata_template.csv``:
   one row per extracted region of every slide (from the ``<slide>_region_offsets.csv`` files), the metadata
   columns empty. It never writes ``metadata.csv``; an existing template is updated (new regions and columns
   added, values already in it kept), never replaced.
b) ``annotation_trial.sh prepare <TMA>``: ``download/<TMA>_metadata.csv`` = the slide's rows of
   ``<root_path>/metadata.csv`` (the master), or of the template while there is no master yet.
c) ``annotation_trial.sh copy-uploads <TMA>``: a filled ``upload/<TMA>_metadata.csv`` is checked, the master
   backed up (``metadata.csv.bak_<YYYYMMDD-HHMM>``) and the worksheet merged into it: empty cells are filled,
   new columns and regions added, a filled value is NEVER overwritten (a different value is reported as a
   conflict and the master value kept). The report (``metadata_merge_<TMA>_<stamp>.csv``: every filled cell,
   added column/region and conflict) is written next to the master.

All tables are handled as text (no number parsing), so values come back exactly as they were written.
``qptiff_file`` + ``region`` (as a number: "7" = "007") are the key, as in phenalizer.metadata.read_metadata.
"""
import datetime
import glob
import os
import re
import shutil

import pandas as pd

DEFAULT_COLUMNS = ["tissue_type", "seg_category", "region_type"]
KEY_COLUMNS = ["qptiff_file", "region", "unique_region", "tma"]
DERIVED = ("unique_region", "tma")       # made from the keys: never added to the master, never merged
ALLOWED = {"region_type": ("data", "control")}       # empty is allowed too (not filled in yet)
OFFSETS_SUFFIX = "_region_offsets.csv"
TEMPLATE_NAME = "metadata_template.csv"
MASTER_NAME = "metadata.csv"
REPORT_COLUMNS = ["unique_region", "column", "action", "master_value", "upload_value"]


class SheetError(ValueError):
    """A metadata file that cannot be used as it is (nothing was written)."""


# ------------------------------------------------------------------------------------------ template
def tma_of(stem):
    m = re.search(r"_(TMA\d+)_", stem + "_")
    return m.group(1) if m else ""


def template(offsets_paths, columns=DEFAULT_COLUMNS, only=None):
    """One row per region of every offsets file; ``only``: keep slides whose tma (e.g. "TMA5") is in it."""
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


def write(df, out, force=False, sep=",", encoding="utf-8"):
    """Write a template or worksheet (atomically). Never writes a file called metadata.csv."""
    if os.path.basename(out).lower() == MASTER_NAME:
        raise ValueError("refusing to write metadata.csv: the template must not replace a real metadata file")
    if os.path.exists(out) and not force:
        raise FileExistsError(f"{out} exists (--force replaces a template)")
    _write_atomic(df, out, sep, encoding)


def _write_atomic(df, out, sep=",", encoding="utf-8"):
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    df.to_csv(out + ".part", index=False, sep=sep, encoding=encoding)
    os.replace(out + ".part", out)


def update_template(offsets_paths, out, columns=DEFAULT_COLUMNS):
    """Write ``out`` (metadata_template.csv) from the offsets, or bring an existing one up to date: new regions
    and columns are added, a value already in it is kept, no row is removed. Returns a one-line note."""
    new = template(offsets_paths, columns)
    if not os.path.exists(out):
        write(new, out)
        return f"{out}: written, {len(new)} regions of {new.qptiff_file.nunique()} slides"
    old, sep, enc = read_sheet(out)
    merged, report = merge(old, new.astype(str))
    added = report[report.action == "added_row"]
    cols = report[report.action == "added_column"]
    gone = sorted(set(_keys(old)) - set(_keys(new)))
    if len(added) or len(cols):
        if "tma" in merged.columns:            # same order as a fresh template: TMA number, slide, region
            order = pd.DataFrame({"t": pd.to_numeric(merged["tma"].str.replace("TMA", "", regex=False), errors="coerce"),
                                  "q": merged["qptiff_file"], "r": pd.to_numeric(merged["region"], errors="coerce")})
            merged = merged.loc[order.sort_values(["t", "q", "r"]).index].reset_index(drop=True)
        write(merged, out, force=True, sep=sep, encoding=enc)
        note = f"{out}: updated, {len(added)} regions and {len(cols)} columns added ({len(merged)} regions)"
    else:
        note = f"{out}: unchanged ({len(old)} regions)"
    if gone:
        note += f"; {len(gone)} regions in it have no offsets row any more (kept): {gone[:5]}"
    return note


# ------------------------------------------------------------------------------------------ reading
def read_sheet(path):
    """A template, worksheet or metadata.csv as text: (table, separator, encoding).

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


def check(path):
    """Problems of a filled template/worksheet/metadata file: values outside ALLOWED, unique_region not matching
    qptiff_file + region, duplicate regions. Returns a list of messages (empty = fine)."""
    try:
        raw, _, _ = read_sheet(path)
        keys = _keys(raw)
    except SheetError as e:
        return [str(e)]
    problems = []
    names = raw["unique_region"].str.strip() if "unique_region" in raw.columns else pd.Series([""] * len(raw))
    for col, allowed in ALLOWED.items():
        if col in raw.columns:
            for i in raw.index[~raw[col].str.strip().isin(("",) + allowed)]:
                problems.append(f"{names[i] or keys[i]}: {col} = {raw.at[i, col]!r} (allowed: {', '.join(allowed)} or empty)")
    problems += [f"row {i + 2}: unique_region {g!r} is not qptiff_file + _reg + region ({k!r})"
                 for i, (g, k) in enumerate(zip(names, keys)) if g and g != k]
    dup = pd.Series(keys)[pd.Series(keys).duplicated()].tolist()
    if dup:
        problems.append(f"regions listed twice: {dup[:5]}")
    return problems


# ------------------------------------------------------------------------------------------ worksheet
def slide_of(crops, tag):
    """The one slide whose offsets file name contains _<tag>_ (e.g. TMA5; TMA1 does not match TMA10)."""
    hits = sorted(glob.glob(os.path.join(glob.escape(str(crops)), f"*_{glob.escape(tag)}_*{OFFSETS_SUFFIX}")))
    if len(hits) != 1:
        raise SheetError(f"{len(hits)} offsets files match *_{tag}_*{OFFSETS_SUFFIX} in {crops}: {hits}")
    return os.path.basename(hits[0])[: -len(OFFSETS_SUFFIX)]


def worksheet(stem, offsets_path, master=None, template_path=None, columns=DEFAULT_COLUMNS):
    """The slide's rows for the annotator: (table, note).

    From the master (metadata.csv) if it exists, else from the template file, else from the offsets. Regions
    of the slide (offsets) that the source lacks are added with empty values; the template columns that the
    source lacks are added empty. Columns: qptiff_file, region, unique_region, then the metadata columns."""
    regions = template([offsets_path], columns)
    regions = regions[regions.qptiff_file == stem].astype(str)
    if master and os.path.exists(master):
        src, what = read_sheet(master)[0], f"master {os.path.basename(master)}"
    elif template_path and os.path.exists(template_path):
        src, what = read_sheet(template_path)[0], f"template {os.path.basename(template_path)} (no master yet)"
    else:
        src, what = regions, "offsets (no master, no template)"
    src = src.assign(qptiff_file=src["qptiff_file"].str.strip())
    rows = src[src.qptiff_file == stem].copy()
    rows["unique_region"] = _keys(rows) if len(rows) else []
    if rows["unique_region"].duplicated().any():
        raise SheetError(f"{what}: regions listed twice: {rows.loc[rows.unique_region.duplicated(), 'unique_region'].tolist()[:5]}")
    meta_cols = [c for c in src.columns if c not in KEY_COLUMNS] + [c for c in columns if c not in src.columns]
    missing = regions[~regions.unique_region.isin(rows.unique_region)]
    out = pd.concat([rows, missing[["qptiff_file", "region", "unique_region"]]], ignore_index=True)
    for c in meta_cols:
        out[c] = out[c].fillna("") if c in out.columns else ""
    out = out[["qptiff_file", "region", "unique_region"] + meta_cols]
    out = out.assign(_r=pd.to_numeric(out.region)).sort_values("_r").drop(columns="_r").reset_index(drop=True)
    other = sorted(set(rows.unique_region) - set(regions.unique_region))
    note = f"{len(out)} regions from the {what}" + (f", {len(missing)} added from the offsets" if len(missing) and len(rows) else "")
    if other:
        note += f"; {len(other)} rows of the source are not in the offsets (kept): {other[:5]}"
    return out, note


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
            row.update(qptiff_file=r["qptiff_file"].strip(), region=r["region"].strip())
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
                out.at[i, c] = str(r[c]).strip()
                report.append(dict(unique_region=k, column=c, action="filled", master_value="", upload_value=s))
            else:
                report.append(dict(unique_region=k, column=c, action="conflict", master_value=b, upload_value=s))
    return out, pd.DataFrame(report, columns=REPORT_COLUMNS)


def merge_upload(master, upload, stem, tag, template_path=None, now=None):
    """Check ``upload`` (a filled worksheet of slide ``stem``), back up ``master`` and merge the worksheet into it.

    Without a master yet, it is made from the template (all slides) or, without one, from the worksheet.
    Nothing is written when the check fails. The master is backed up and written only when something changes.
    Returns a dict: filled, conflicts, added_columns, added_rows, backup, report, master_written."""
    problems = check(upload)
    if problems:
        raise SheetError(f"{upload}: not merged, fix it first:\n  " + "\n  ".join(problems))
    sheet, _, _ = read_sheet(upload)
    sheet = sheet.assign(qptiff_file=sheet["qptiff_file"].str.strip())
    other = sorted(set(sheet.qptiff_file) - {stem})
    if other:
        raise SheetError(f"{upload}: rows of other slides than {stem}: {other[:3]}; not merged")
    if os.path.exists(master):
        base, sep, enc = read_sheet(master)
        source = "master"
    elif template_path and os.path.exists(template_path):
        base, sep, enc = read_sheet(template_path)
        base = base.drop(columns=[c for c in DERIVED if c in base.columns])
        source = f"new master from {os.path.basename(template_path)}"
    else:
        base, sep, enc = sheet.iloc[0:0][["qptiff_file", "region"]], ",", "utf-8"
        source = "new master from the worksheet"
    merged, report = merge(base, sheet)
    now = now or datetime.datetime.now()
    stamp = now.strftime("%Y%m%d-%H%M")
    folder = os.path.dirname(os.path.abspath(master))
    rep_path = _free(os.path.join(folder, f"metadata_merge_{tag}_{stamp}.csv"))
    n = report.action.value_counts()
    res = dict(source=source, filled=int(n.get("filled", 0)), conflicts=int(n.get("conflict", 0)),
               added_columns=int(n.get("added_column", 0)), added_rows=int(n.get("added_row", 0)),
               backup=None, report=rep_path, master_written=False)
    changed = res["filled"] or res["added_columns"] or res["added_rows"] or not os.path.exists(master)
    if changed:
        part = master + ".part"
        merged.to_csv(part, index=False, sep=sep, encoding=enc)
        try:                                   # the new master must read back as the same table
            back, _, _ = read_sheet(part)
            if back.shape != merged.shape or _keys(back) != _keys(merged):
                raise SheetError("the written master does not read back as the merged table")
        except Exception:
            os.remove(part)
            raise
        if os.path.exists(master):
            res["backup"] = _free(f"{master}.bak_{stamp}")
            shutil.copy2(master, res["backup"])
        os.replace(part, master)
        res["master_written"] = True
    report.insert(0, "upload", os.path.basename(upload))
    report.to_csv(rep_path, index=False)
    return res


def _free(path):
    """``path``, or path_2, path_3 ... if it exists (two merges in the same minute)."""
    if not os.path.exists(path):
        return path
    root, ext = os.path.splitext(path) if path.endswith(".csv") else (path, "")
    i = 2
    while os.path.exists(f"{root}_{i}{ext}"):
        i += 1
    return f"{root}_{i}{ext}"
