"""Region metadata: read metadata.csv, map it into adata.obs, and re-map it later.

metadata.csv has one row per region, with the keys ``qptiff_file`` and ``region`` (a plain
number, e.g. 7) and any number of metadata columns (sample, condition, tissue_type, ...).
Each row belongs to the region ``<qptiff_file>_reg<3-digit region>`` (= obs ``unique_region``).

Notebook 03.1 maps the metadata once (``read_metadata`` + ``map_metadata``). Nothing numeric
in 03.1 depends on it, so new or corrected metadata can be put into an existing AnnData
without running 03.1 again (notebook 03.2, ``tools/remap_metadata.py``)::

    from phenalizer.metadata import diff_metadata, remap_metadata
    print(diff_metadata(adata, "metadata.csv"))      # what would change; changes nothing
    remap_metadata(adata, "metadata.csv", settings)  # apply; logged in adata.uns["metadata_remap"]

Empty values: they are listed (``check_empty_values``). The run stops only when a column
used by ``clustering.subset`` is empty somewhere, because 04 would silently leave those
cells out.
"""
import difflib
import glob
import hashlib
import json
import os
import shutil
import warnings
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

KEYS = ("qptiff_file", "region")
# Columns kept by read_metadata even when empty in every row: notebook 01 writes them empty into a new
# metadata.csv (phenalizer/metadata_sheet.py). Kept, they are in uns["metadata_columns"] from the start, so a
# value filled in later shows in 03.2 as a change "<empty> -> value", and an empty one used by
# clustering.subset stops 03.1/03.2 instead of vanishing.
# seg_model: the segmenter ID to use for the region (a segmentation version of settings.yaml, e.g. mesmer_v1, or a
# trained model's ID); what really segmented it is obs["seg_model_used"] (segmentation records, 03.1).
MANAGED_COLUMNS = ("tissue_type", "seg_model", "region_type")
SEG_MODEL, SEG_MODEL_USED = "seg_model", "seg_model_used"
METADATA_STAGES = ("segmentation_round2", "preprocessing", "clustering")   # required_before, in pipeline order
RUNNER_DIR = "_runner"         # tools/segment_regions.py: <segmentation_dir_02>/_runner/<unique_region>.done.json
EMPTY = "<empty>"
PREPROCESSED_H5AD = "03_Metadata-mapped_pre-processed.h5ad"
CLUSTER_PREFIXES = ("flowSOM", "leiden", "louvain")


class MetadataError(ValueError):
    """A problem with the metadata that has to be fixed before going on."""


# ---------------------------------------------------------------------------------- reading
def _clean_columns(df):
    df.columns = (
        pd.Index(df.columns)
        .astype(str)
        .str.replace("﻿", "", regex=False)
        .str.strip()
    )
    df = df.loc[:, ~df.columns.str.match(r"^Unnamed:\s*\d+$", na=False)]
    empty = [c for c in df.columns if df[c].isna().all() and c not in MANAGED_COLUMNS]
    return df.drop(columns=empty)


def _read_csv(path, sep=","):
    """pd.read_csv in UTF-8 (BOM stripped from the names later), else cp1252 (Excel's plain 'CSV')."""
    try:
        return pd.read_csv(path, sep=sep)
    except UnicodeDecodeError:
        return pd.read_csv(path, sep=sep, encoding="cp1252")


def read_metadata(path):
    """Read metadata.csv (comma or semicolon separated) and add ``unique_region``.

    Columns: BOM and spaces stripped from the names, 'Unnamed' columns and columns empty in every row
    dropped, except MANAGED_COLUMNS (kept empty). UTF-8 with or without BOM, or cp1252.
    ``qptiff_file`` is stripped, ``region`` becomes a 3-digit string ("7" -> "007") and
    ``unique_region`` = qptiff_file + "_reg" + region. Reading a table cleaned this way
    once more gives the same table.
    """
    meta_comma = _clean_columns(_read_csv(path))
    meta_semicolon = _clean_columns(_read_csv(path, sep=";"))
    required = set(KEYS)
    if required.issubset(meta_comma.columns):
        print("Loaded metadata as comma-separated CSV.")
        meta = meta_comma
    elif required.issubset(meta_semicolon.columns):
        print("Loaded metadata as semicolon-separated CSV.")
        meta = meta_semicolon
    else:
        print("Could not find required columns after trying ',' and ';'.")
        print("Columns with comma parsing:", list(meta_comma.columns))
        print("Columns with semicolon parsing:", list(meta_semicolon.columns))
        raise KeyError("Required columns 'qptiff_file' and/or 'region' not found in metadata.csv.")

    meta["qptiff_file"] = meta["qptiff_file"].astype(str).str.strip()
    # region is unpadded in metadata -> integer -> 3-digit string
    region_num = pd.to_numeric(meta["region"], errors="coerce")
    if region_num.isna().any():
        bad = meta.loc[region_num.isna(), ["qptiff_file", "region"]]
        raise ValueError(
            "metadata.csv has non-numeric region values. Bad rows:\n" + bad.to_string(index=False)
        )
    meta["region"] = region_num.astype(int).map(lambda x: f"{x:03d}")
    made = (meta["qptiff_file"] + "_reg" + meta["region"]).astype(str).str.strip()
    if "unique_region" in meta.columns:   # in the file only as a help: never used for the join
        given = meta["unique_region"].astype(str).str.strip()
        bad = (given != made) & meta["unique_region"].notna() & (given != "")
        if bad.any():
            print(f"*** WARNING: {int(bad.sum())} row(s) have a unique_region that is not qptiff_file + _reg + region "
                  f"(a hand-edit error?); qptiff_file + region are used: "
                  f"{list(zip(given[bad], made[bad]))[:5]}")
    meta["unique_region"] = made
    return meta


def _as_table(meta):
    return read_metadata(meta) if isinstance(meta, (str, os.PathLike)) else meta


def metadata_columns_of(meta):
    """The metadata columns proper: everything except the keys and unique_region."""
    return [c for c in meta.columns if c not in KEYS + ("unique_region",)]


# ---------------------------------------------------------------------------------- mapping
def map_metadata(adata, meta, verbose=True):
    """Write every column of ``meta`` into ``adata.obs``, by unique_region (03.1's mapping).

    Duplicate unique_region rows: warned, the first row is kept. Regions without a row get
    empty values in all columns (keys included). Sets ``adata.uns["metadata_columns"]``.
    Returns the one-row-per-region table (``region_table``).
    """
    meta = _as_table(meta).copy()
    if "unique_region" not in adata.obs.columns:
        raise KeyError("adata.obs is missing required key column: unique_region")

    adata.obs["unique_region"] = adata.obs["unique_region"].astype(str).str.strip()
    meta["unique_region"] = meta["unique_region"].astype(str).str.strip()

    if meta["unique_region"].duplicated().any():
        dups = meta.loc[meta["unique_region"].duplicated(), "unique_region"].unique().tolist()
        print(f"Warning: duplicate unique_region in metadata. Keeping first row for: {dups}")
    meta_unique = meta.drop_duplicates(subset=["unique_region"]).set_index("unique_region")

    meta_cols = [c for c in meta.columns if c != "unique_region"]
    metadata_columns = metadata_columns_of(meta)
    adata.uns["metadata_columns"] = metadata_columns
    for col in meta_cols:
        adata.obs[col] = adata.obs["unique_region"].map(meta_unique[col])

    missing_regions = sorted(set(adata.obs["unique_region"]) - set(meta_unique.index))
    n_missing_cells = adata.obs["unique_region"].isin(missing_regions).sum()
    if verbose:
        print(f"Mapped {len(meta_cols)} metadata columns: {meta_cols}")
        if missing_regions:
            print(
                f"\n*** WARNING: {len(missing_regions)} unique_region value(s) were NOT found in metadata. ***\n"
                f"    Affected regions: {missing_regions}\n"
                f"    Affected cells:   {n_missing_cells} out of {adata.n_obs}\n"
                f"    These cells have NaN in all mapped metadata columns: {meta_cols}\n"
                f"    --> Please add these regions to your metadata.csv before proceeding."
            )
        else:
            print("All adata unique_region values matched metadata. No NaNs introduced.")
    return region_table(adata)


def region_table(adata, metadata_columns=None):
    """One row per region: unique_region, qptiff_file, region and the metadata columns."""
    if metadata_columns is None:
        metadata_columns = list(adata.uns.get("metadata_columns", []))
    cols = ["unique_region", "qptiff_file", "region"] + [c for c in metadata_columns if c in adata.obs.columns]
    cols = [c for c in cols if c in adata.obs.columns]
    return (
        adata.obs[cols]
        .dropna(subset=["unique_region"])
        .drop_duplicates()
        .sort_values(["unique_region"])
    )


def empty_values(table, metadata_columns):
    """{unique_region: [columns with an empty value]} for a region table."""
    cols = [c for c in metadata_columns if c in table.columns]
    if not cols:
        return {}
    empty = table[cols].isna()
    return {region: [c for c in cols if row[c]]
            for region, (_, row) in zip(table["unique_region"], empty.iterrows()) if row.any()}


def print_region_table(adata):
    """03.1's region overview: the table, then a warning for regions with empty values."""
    metadata_columns = list(adata.uns.get("metadata_columns", []))
    table = region_table(adata, metadata_columns)
    print(table.to_string(index=False))
    print(f"\nTotal unique unique_regions: {table.shape[0]}")
    print(f"Metadata columns: {metadata_columns}")
    incomplete = list(empty_values(table, metadata_columns))
    if incomplete:
        print(f"\n*** WARNING: {len(incomplete)} region(s) have empty metadata values: {incomplete}")
    return table


def _subset_columns(settings=None, adata=None):
    cols = {}
    if settings is not None:
        cols.update({c: "clustering.subset (settings.yaml)" for c in settings["clustering"]["subset"]})
    if adata is not None:
        cols.update({c: "clustering.subset (recorded in this file)"
                     for c in dict(adata.uns.get("cluster_subset", {})) if c not in cols})
    return cols


def missing_subset_columns(settings=None, adata=None, columns=None):
    """clustering.subset columns (settings.yaml, and those recorded in ``adata``) that are not in
    ``columns`` (default: adata.obs). Empty list if there is nothing to check against."""
    if columns is None:
        if adata is None:
            return []
        columns = adata.obs.columns
    return sorted(c for c in _subset_columns(settings, adata) if c not in set(columns))


def check_empty_values(adata=None, settings=None, table=None, metadata_columns=None, empty=None):
    """List regions with empty metadata values; stop if a clustering.subset column is empty.

    Give either ``adata`` (its region table is used) or ``empty`` ({region: [columns]}).
    Returns {region: [columns]}. Raises MetadataError when a column used by
    ``clustering.subset`` (from ``settings`` or recorded in the file) is empty in any region,
    because 04 would leave those cells out without a message, or when such a column is not in
    ``adata.obs`` at all (e.g. dropped by read_metadata because it was empty in every row).
    """
    missing = missing_subset_columns(settings, adata)
    if missing:
        raise MetadataError(
            f"Column(s) {missing} are used by clustering.subset but are not in the data (not in metadata.csv, "
            "or empty in every row and therefore dropped). 04 could not select its cells. Add and fill them in "
            "metadata.csv, then re-map with notebook 03.2 (or tools/remap_metadata.py)."
        )
    if empty is None:
        if metadata_columns is None:
            metadata_columns = list(adata.uns.get("metadata_columns", []))
        if table is None:
            table = region_table(adata, metadata_columns)
        empty = empty_values(table, metadata_columns)
    if not empty:
        print("No empty metadata values.")
        return empty
    print(f"*** WARNING: {len(empty)} region(s) have empty metadata values:")
    for region, cols in empty.items():
        print(f"    {region}: {cols}")
    subset_cols = _subset_columns(settings, adata)
    blocking = {r: [c for c in cols if c in subset_cols] for r, cols in empty.items()}
    blocking = {r: cols for r, cols in blocking.items() if cols}
    if blocking:
        lines = "\n".join(f"    {r}: {cols}" for r, cols in blocking.items())
        used = sorted({c for cols in blocking.values() for c in cols})
        raise MetadataError(
            f"Column(s) {used} are used by clustering.subset but empty in {len(blocking)} region(s):\n{lines}\n"
            "04 would leave these cells out. Fill them in metadata.csv, then re-map with notebook 03.2 "
            "(or tools/remap_metadata.py); 03.1 does not need to run again."
        )
    return empty


# ---------------------------------------------------------------------------------- data dictionary
def metadata_spec(settings):
    """The metadata section of ``settings`` ({} without one, or for a plain dict / None: no checks)."""
    get = getattr(settings, "metadata_spec", None)
    return get() if callable(get) else {}


def _is_empty(v):
    return v is None or (not isinstance(v, str) and pd.isna(v)) or str(v).strip() == ""


def _row_names(df):
    """unique_region of every row (from qptiff_file + region; 'row N' where that fails)."""
    q = df["qptiff_file"].astype(str).str.strip() if "qptiff_file" in df.columns else pd.Series([""] * len(df))
    r = pd.to_numeric(df["region"].astype(str).str.strip(), errors="coerce") if "region" in df.columns \
        else pd.Series([np.nan] * len(df))
    return [f"{a}_reg{int(b):03d}" if a and not pd.isna(b) else f"row {i + 2}"
            for i, (a, b) in enumerate(zip(q, r))]


def nearest(value, allowed):
    """The allowed value closest to ``value``: same apart from case/spaces first, else the most similar one."""
    v = str(value).strip().lower()
    for a in allowed:
        if a.strip().lower() == v:
            return a
    hit = difflib.get_close_matches(v, [a.lower() for a in allowed], n=1, cutoff=0.0)
    return next(a for a in allowed if a.lower() == hit[0]) if hit else None


def _stage_reached(required, stage):
    return required is not None and stage is not None and METADATA_STAGES.index(required) <= METADATA_STAGES.index(stage)


def validation_problems(df, settings, stage=None, partial=False):
    """Problems of a metadata table against the settings' metadata section; [] without a section (no checks).

    Each problem names the region, column, value and a suggestion:
    * a non-empty value outside a column's allowed list (exact match: case and spaces count), with the nearest
      allowed value; seg_model's allowed values are the segmentation versions (Settings.metadata_spec);
    * seg_model missing or empty (every region needs its segmenter ID);
    * with ``stage`` (segmentation_round2 | preprocessing | clustering): a column whose required_before is that
      stage or an earlier one that is missing or empty; at preprocessing/clustering also a clustering.subset
      column that is missing or empty somewhere (04 would leave those cells out).
    Free-text columns pass with any value. ``partial`` (a worksheet to merge: empty cells never change the
    master): only the values are checked, not missing columns or empty cells."""
    spec = metadata_spec(settings)
    if not spec:
        return []
    names = _row_names(df)
    problems = []
    for col, sp in spec.items():
        allowed = sp["allowed"]
        if col not in df.columns:
            if partial:
                continue
            if col == SEG_MODEL or _stage_reached(sp["required_before"], stage):
                need = "every region needs its segmenter ID" if col == SEG_MODEL else f"needed before {sp['required_before']}"
                problems.append(f"column {col} is missing ({need}; e.g. {sp.get('new_rows') or sp.get('example') or ''})")
            continue
        for name, v in zip(names, df[col]):
            if _is_empty(v):
                if col == SEG_MODEL and not partial:
                    problems.append(f"{name}: {col} is empty -> fill in a segmenter ID, e.g. {sp.get('new_rows')!r} "
                                    f"(allowed: {', '.join(allowed)})")
                continue
            if col == SEG_MODEL and "__" in str(v):
                problems.append(f"{name}: {col} = {str(v)!r} contains '__' (it separates region and seg_model in the "
                                "segmentation file names; no segmenter ID may contain it)")
                continue
            if allowed is not None and str(v) not in allowed:
                problems.append(f"{name}: {col} = {str(v)!r} is not allowed -> did you mean {nearest(v, allowed)!r}? "
                                f"(allowed: {', '.join(allowed)}; exact spelling, case and spaces count)")
        if col != SEG_MODEL and _stage_reached(sp["required_before"], stage):
            empty = [n for n, v in zip(names, df[col]) if _is_empty(v)]
            if empty:
                problems.append(f"column {col} is empty in {len(empty)} region(s) but needed before "
                                f"{sp['required_before']}: {empty[:10]}{' ...' if len(empty) > 10 else ''}")
    if stage in ("preprocessing", "clustering"):
        for col in settings["clustering"]["subset"]:
            if col not in df.columns:
                problems.append(f"column {col} is used by clustering.subset but is not in the metadata: add and fill it")
            else:
                empty = [n for n, v in zip(names, df[col]) if _is_empty(v)]
                if empty and not _stage_reached(spec.get(col, {}).get("required_before"), stage):
                    problems.append(f"column {col} is used by clustering.subset but empty in {len(empty)} region(s): "
                                    f"{empty[:10]}{' ...' if len(empty) > 10 else ''}")
    return problems


def validate(df, settings, stage=None, source="metadata", partial=False):
    """Stop (MetadataError) if ``df`` breaks the settings' metadata section (see validation_problems).
    No metadata section in settings.yaml: no checks. Returns ``df``."""
    problems = validation_problems(df, settings, stage, partial)
    if problems:
        shown = problems[:40]
        more = f"\n  ... and {len(problems) - 40} more" if len(problems) > 40 else ""
        raise MetadataError(f"{source}: {len(problems)} problem(s) against the metadata section of "
                            f"{getattr(settings, 'path', 'settings.yaml')}:\n  " + "\n  ".join(shown) + more)
    return df


def seg_models(meta, settings, regions=None):
    """{unique_region: seg_model} for the segmenter's model selection, validated first (allowed IDs, none empty).
    ``regions``: the regions to be segmented; each must have a metadata row. ``meta``: path or read_metadata table."""
    meta = _as_table(meta)
    validate(meta, settings, stage="segmentation_round2", source="seg_model")
    by = dict(zip(meta["unique_region"], meta[SEG_MODEL].astype(str).str.strip()))
    if regions is not None:
        lacking = [r for r in regions if r not in by]
        if lacking:
            raise MetadataError(f"seg_model: {len(lacking)} region(s) to segment have no row in metadata.csv: "
                                f"{lacking[:10]}")
        by = {r: by[r] for r in regions}
    return by


def segmentation_used(segmentation_dir, regions):
    """{unique_region: segmentation version that made its masks} from the segmentation records:
    <segmentation_dir>/_runner/<unique_region>.done.json (tools/segment_regions.py), else the one
    segmentation_<version>.yaml of the folder (notebook 02.1) for every region; "" where it is not known
    (no record, or several versions' records and no per-region one)."""
    folder = str(segmentation_dir)
    records = sorted(glob.glob(os.path.join(glob.escape(folder), "segmentation_*.yaml")))
    versions = []
    for p in records:
        with open(p) as f:
            v = (yaml.safe_load(f) or {}).get("segmentation_version")
        if v:
            versions.append(str(v))
    folder_version = versions[0] if len(set(versions)) == 1 else ""
    out = {}
    for r in regions:
        done = os.path.join(folder, RUNNER_DIR, f"{r}.done.json")
        if os.path.exists(done):
            with open(done) as f:
                rec = json.load(f)
            # record version 2 (phenalizer/segstate.py): seg_model = the ID used; older records: the version
            out[r] = str(rec.get("seg_model") or rec.get("segmentation_version") or "")
        else:
            out[r] = folder_version
    return out


def resegment_list(adata, verbose=True):
    """Regions whose seg_model (metadata) differs from seg_model_used (what segmented them): re-segment these.
    [] if either column is missing. Returns [(unique_region, seg_model, seg_model_used)]."""
    obs = adata.obs
    if SEG_MODEL not in obs.columns or SEG_MODEL_USED not in obs.columns:
        return []
    t = obs[["unique_region", SEG_MODEL, SEG_MODEL_USED]].astype(str).drop_duplicates("unique_region")
    t = t.replace({"nan": ""})
    rows = [(r, a, b) for r, a, b in t.itertuples(index=False) if a.strip() != b.strip()]
    if verbose:
        if rows:
            print(f"*** {len(rows)} region(s) were segmented with another model than their seg_model: "
                  "re-segment these:")
            for r, a, b in sorted(rows):
                print(f"    {r}: seg_model {a or EMPTY}, segmented with {b or '<unknown>'}")
        else:
            print("seg_model = seg_model_used in every region.")
    return sorted(rows)


def check_metadata_03(adata, meta, settings, segmentation_dir=None):
    """03.1's metadata checks when settings.yaml has a metadata section (otherwise nothing is done):
    validate the table (stage preprocessing), write obs["seg_model_used"] from the segmentation records
    of ``segmentation_dir``, list the regions to re-segment. Returns that list (or None without a section)."""
    if not metadata_spec(settings):
        return None
    validate(meta, settings, stage="preprocessing", source="metadata.csv")
    if segmentation_dir is not None:
        used = segmentation_used(segmentation_dir, sorted(set(adata.obs["unique_region"].astype(str))))
        adata.obs[SEG_MODEL_USED] = adata.obs["unique_region"].astype(str).map(used).astype(str)
    return resegment_list(adata)


def save_metadata_copy(path, folder, name):
    """Copy the metadata file that was used next to the results."""
    target = Path(folder) / name
    shutil.copyfile(path, target)
    return target


# ---------------------------------------------------------------------------------- diff
def _norm(v):
    """Comparable form of one value: None for empty, float for numbers, else text."""
    if v is None or (not isinstance(v, str) and pd.isna(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return str(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return float(v)
    return str(v)


def _fmt(v):
    v = _norm(v)
    if v is None:
        return EMPTY
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v)


@dataclass
class MetadataDiff:
    """What re-mapping a metadata file would change in an AnnData (``diff_metadata``)."""

    changes: pd.DataFrame                      # column, unique_region, old, new, n_cells
    added_columns: list
    removed_columns: list
    regions_without_metadata: dict             # {unique_region: n_cells}
    metadata_without_region: list
    empty_after: dict                          # {unique_region: [columns]} after re-mapping
    duplicates: list
    old_columns_known: bool = True
    metadata_columns: list = field(default_factory=list)

    @property
    def changed_regions(self):
        """{column: [unique_region, ...]} for every column with a change."""
        return {c: sorted(g["unique_region"]) for c, g in self.changes.groupby("column", sort=False)}

    @property
    def changed_columns(self):
        """Columns whose values change, plus added and removed columns."""
        cols = list(self.changes["column"].unique())
        return cols + [c for c in self.added_columns + self.removed_columns if c not in cols]

    @property
    def has_changes(self):
        return bool(len(self.changes) or self.added_columns or self.removed_columns)

    def report(self):
        out = []
        if not self.old_columns_known:
            out.append("NOTE: this file has no uns['metadata_columns'] (made before 2026-11-24); old metadata "
                       "columns taken as the new columns found in obs, removed columns cannot be detected.")
        if self.duplicates:
            out.append(f"Duplicate unique_region in the metadata (first row is used): {self.duplicates}")
        out.append(f"Columns added:   {self.added_columns or 'none'}")
        out.append(f"Columns removed: {self.removed_columns or 'none'}")
        if len(self.changes):
            n_reg = self.changes["unique_region"].nunique()
            out.append(f"\nChanged values: {len(self.changes)} in {n_reg} region(s), "
                       f"{int(self.changes.drop_duplicates('unique_region')['n_cells'].sum())} cells")
            for col, g in self.changes.groupby("column", sort=False):
                out.append(f"  {col} ({len(g)} region(s)):")
                for _, r in g.iterrows():
                    out.append(f"    {r['unique_region']}: {r['old']} -> {r['new']}  ({r['n_cells']} cells)")
        else:
            out.append("\nChanged values: none")
        if self.regions_without_metadata:
            out.append(f"\nRegions in the AnnData without a metadata row ({len(self.regions_without_metadata)}; "
                       "all their metadata columns, qptiff_file and region become empty):")
            out += [f"    {r} ({n} cells)" for r, n in self.regions_without_metadata.items()]
        else:
            out.append("\nRegions without a metadata row: none")
        if self.metadata_without_region:
            out.append(f"\nMetadata rows without a region in this AnnData ({len(self.metadata_without_region)}):")
            out += [f"    {r}" for r in self.metadata_without_region]
        else:
            out.append("\nMetadata rows without a region: none")
        if self.empty_after:
            out.append(f"\nRegions with empty values after re-mapping ({len(self.empty_after)}):")
            out += [f"    {r}: {cols}" for r, cols in self.empty_after.items()]
        else:
            out.append("\nRegions with empty values after re-mapping: none")
        out.append("\nRESULT: " + ("CHANGES (see above)" if self.has_changes else "NO CHANGES"))
        return "\n".join(out)

    __str__ = report

    def __repr__(self):
        return f"MetadataDiff({len(self.changes)} changed values, added {self.added_columns}, removed {self.removed_columns})"


def diff_metadata(adata, meta):
    """Compare the metadata in ``adata`` with a metadata file or table. Changes nothing.

    Per column and region: old -> new value (an empty value counts as a value). Also columns
    added/removed, regions without a metadata row, metadata rows without a region, duplicate
    rows and the regions that have empty values afterwards. Print the result for a report.
    """
    meta = _as_table(meta).copy()
    meta["unique_region"] = meta["unique_region"].astype(str).str.strip()
    duplicates = meta.loc[meta["unique_region"].duplicated(), "unique_region"].unique().tolist()
    meta_u = meta.drop_duplicates(subset=["unique_region"]).set_index("unique_region")

    obs = adata.obs
    ur = obs["unique_region"].astype(str).str.strip()
    n_cells = ur.value_counts()
    regions = sorted(n_cells.index)

    new_cols = metadata_columns_of(meta)
    old_known = "metadata_columns" in adata.uns
    old_cols = list(adata.uns["metadata_columns"]) if old_known else [c for c in new_cols if c in obs.columns]
    added = [c for c in new_cols if c not in old_cols]
    removed = [c for c in old_cols if c not in new_cols]

    present = [c for c in new_cols if c in obs.columns]
    old_tab = obs[present].copy()
    old_tab.index = ur.to_numpy()
    old_tab = old_tab[~old_tab.index.duplicated()].reindex(regions)
    new_tab = meta_u.reindex(regions)

    rows = []
    for col in new_cols:
        for region in regions:
            old = old_tab.at[region, col] if col in present else None
            new = new_tab.at[region, col]
            if _norm(old) != _norm(new):
                rows.append((col, region, _fmt(old), _fmt(new), int(n_cells[region])))
    changes = pd.DataFrame(rows, columns=["column", "unique_region", "old", "new", "n_cells"])

    without = {r: int(n_cells[r]) for r in regions if r not in meta_u.index}
    empty_after = empty_values(new_tab.loc[[r for r in regions if r in meta_u.index]]
                               .reset_index(names="unique_region"), new_cols)
    return MetadataDiff(
        changes=changes,
        added_columns=added,
        removed_columns=removed,
        regions_without_metadata=without,
        metadata_without_region=sorted(set(meta_u.index) - set(regions)),
        empty_after=empty_after,
        duplicates=duplicates,
        old_columns_known=old_known,
        metadata_columns=new_cols,
    )


# ---------------------------------------------------------------------------------- re-mapping
def is_clustered(adata):
    """True for an AnnData from 04 or PDO finding (not a plain 03.1 output)."""
    return ("cluster_subset" in adata.uns or "normalisation" in adata.uns or "PDO_id" in adata.obs.columns
            or any(str(c).startswith(CLUSTER_PREFIXES) for c in adata.obs.columns))


def columns_used_by_clustering(settings=None, adata=None):
    """{obs column: [where it is used]} for clustering.subset, .exclude and .normalisation.scope.

    From ``settings`` (settings.yaml) and, for a clustered AnnData, from what the file
    recorded (uns["cluster_subset"], uns["normalisation"]).
    """
    used = {}

    def add(col, where):
        if col in ("all", "unique_region"):
            return
        used.setdefault(str(col), [])
        if where not in used[str(col)]:
            used[str(col)].append(where)

    if settings is not None:
        cl = settings["clustering"]
        for c in cl["subset"]:
            add(c, "clustering.subset")
        for c in cl["exclude"]:
            add(c, "clustering.exclude")
        if cl["normalisation"]["method"] == "zscore":
            add(cl["normalisation"]["scope"], "clustering.normalisation.scope")
    if adata is not None:
        for c in dict(adata.uns.get("cluster_subset", {})):
            add(c, "clustering.subset")
        norm = dict(adata.uns.get("normalisation", {}))
        for c in dict(norm.get("exclude", {}) or {}):
            add(c, "clustering.exclude")
        if norm.get("method") == "zscore" and norm.get("scope"):
            add(norm["scope"], "clustering.normalisation.scope")
    return used


def _entering_subset(adata, meta, settings=None):
    """Metadata rows of regions not in a clustered AnnData that would now pass the subset."""
    subset = {c: [str(v) for v in np.atleast_1d(vals)] for c, vals in dict(adata.uns.get("cluster_subset", {})).items()}
    if settings is not None:
        subset.update(settings["clustering"]["subset"])
    if not subset:
        return []
    meta = meta.drop_duplicates(subset=["unique_region"])
    rows = meta[~meta["unique_region"].isin(set(adata.obs["unique_region"].astype(str)))]
    keep = np.ones(len(rows), dtype=bool)
    for col, vals in subset.items():
        if col not in rows.columns:
            return []
        keep &= rows[col].map(_fmt).isin([str(v) for v in vals]).to_numpy()
    exclude = dict(dict(adata.uns.get("normalisation", {})).get("exclude", {}) or {})
    if settings is not None:
        exclude.update(settings["clustering"]["exclude"])
    for col, vals in exclude.items():
        if col in rows.columns:
            keep &= ~rows[col].map(_fmt).isin([str(v) for v in np.atleast_1d(vals)]).to_numpy()
    return sorted(rows.loc[keep, "unique_region"])


def clustering_conflicts(adata, diff, meta=None, settings=None):
    """{column: [uses]} of changed columns that the clustering depends on (rerun 04)."""
    used = columns_used_by_clustering(settings, adata if is_clustered(adata) else None)
    conflicts = {c: used[c] for c in diff.changed_columns if c in used}
    if meta is not None and is_clustered(adata):
        # regions not in this file whose metadata now passes clustering.subset
        entering = _entering_subset(adata, _as_table(meta), settings)
        if entering:
            conflicts["regions that would enter clustering.subset"] = entering
    return conflicts


def preview_remap(adata, path, settings=None):
    """Dry run of ``remap_metadata``: print the diff and what applying it would do. Changes nothing.

    Returns (diff, stop), where ``stop`` lists the reasons ``remap_metadata`` would refuse
    (empty value in a clustering.subset column; clustered AnnData with a change the clustering
    depends on). Without ``settings`` only what a clustered file recorded can be checked.
    """
    meta = read_metadata(path)
    diff = diff_metadata(adata, meta)
    print(diff)
    clustered = is_clustered(adata)
    print(f"\nAnnData type: {'clustered (04 / PDO): label-only changes allowed' if clustered else '03.1 output'}")
    if settings is None:
        print("No settings given: clustering.subset/exclude/normalisation.scope of settings.yaml not checked.")
    stop = []
    conflicts = clustering_conflicts(adata, diff, meta, settings)
    if conflicts:
        if clustered:
            stop.append(f"changes touch what the clustering depends on: {conflicts}; "
                        "rerun 04 from the re-mapped 03.1 output")
        else:
            print(f"\n*** WARNING: changed column(s) used by the clustering: {conflicts}\n"
                  "    After re-mapping, rerun 04 (its results from the old metadata are out of date).")
    lost = _subset_columns_lost(settings, adata, diff)
    if lost:
        stop.append(f"clustering.subset column(s) {lost} not in the metadata file (or empty in every row); "
                    "add and fill them")
    subset_cols = _subset_columns(settings, adata if clustered else None)
    blocking = {r: [c for c in cols if c in subset_cols] for r, cols in diff.empty_after.items()}
    blocking = {r: cols for r, cols in blocking.items() if cols}
    if blocking:
        stop.append(f"clustering.subset column(s) empty after re-mapping: {blocking}; fill them in the metadata file")
    if metadata_spec(settings):
        problems = validation_problems(meta, settings, stage="preprocessing")
        if problems:
            stop.append(f"{len(problems)} value(s) break the metadata section of settings.yaml:\n        "
                        + "\n        ".join(problems[:40]))
        _report_seg_model_change(adata, diff, meta)
    if stop:
        print("\n*** Applying would STOP:\n" + "\n".join(f"    - {s}" for s in stop))
    elif diff.has_changes:
        print("\nApplying is possible.")
    return diff, stop


def _report_seg_model_change(adata, diff, meta):
    """Print the seg_model changes of a re-mapping and the regions whose new seg_model is not what segmented them."""
    ch = diff.changes[diff.changes["column"] == SEG_MODEL]
    if len(ch):
        print(f"\n*** seg_model changes in {len(ch)} region(s): their cells were segmented with the old model, "
              "the new value asks for another segmentation:")
        for _, r in ch.iterrows():
            print(f"    {r['unique_region']}: {r['old']} -> {r['new']}")
    if SEG_MODEL_USED in adata.obs.columns and SEG_MODEL in meta.columns:
        used = adata.obs[["unique_region", SEG_MODEL_USED]].astype(str).drop_duplicates("unique_region")
        new = dict(zip(meta["unique_region"], meta[SEG_MODEL].astype(str).str.strip()))
        todo = [(r, new.get(r, ""), u) for r, u in used.itertuples(index=False) if new.get(r, "") != u.strip()]
        if todo:
            print(f"\n*** after re-mapping, {len(todo)} region(s) have a seg_model other than the model that "
                  "segmented them (seg_model_used): re-segment these:")
            for r, a, b in sorted(todo):
                print(f"    {r}: seg_model {a or EMPTY}, segmented with {b or '<unknown>'}")


def _subset_columns_lost(settings, adata, diff):
    """clustering.subset columns that the new metadata file does not have and that would not be in obs
    after re-mapping (a metadata column removed from the file, or a column that is in neither)."""
    subset = _subset_columns(settings, adata if is_clustered(adata) else None)
    have = set(diff.metadata_columns) | set(KEYS) | {"unique_region"}
    old_meta = set(adata.uns.get("metadata_columns", []))
    return sorted(c for c in subset if c not in have and (c in old_meta or c not in adata.obs.columns))


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def remap_metadata(adata, path, settings=None, verbose=True):
    """Re-map a metadata file into ``adata`` (in place) and log it. Returns the MetadataDiff.

    Same mapping as 03.1 (``map_metadata``); columns removed from the file are dropped from
    obs, column types are kept (categorical stays categorical), uns["<col>_colors"] of a
    changed column is dropped, and in a PDO AnnData the metadata columns of uns["PDO_table"]
    are updated as well. Every call appends {date, path, md5, changed regions per column}
    to ``adata.uns["metadata_remap"]`` (keys "001", "002", ...).

    Stops (MetadataError) when
    * a column used by clustering.subset would be empty in a region (see check_empty_values);
    * the AnnData is clustered (04 / PDO) and a changed column is used by clustering.subset,
      .exclude or .normalisation.scope, or a region would newly enter the subset:
      then rerun 04 from the re-mapped 03.1 output. Label-only changes are allowed.
    On a 03.1 output such changes only give a warning that 04 has to be run again.
    """
    path = str(path)
    meta = read_metadata(path)
    diff = diff_metadata(adata, meta)
    clustered = is_clustered(adata)
    conflicts = clustering_conflicts(adata, diff, meta, settings)
    if conflicts and clustered:
        raise MetadataError(
            f"This AnnData is clustered (04 / PDO finding), and the changes touch what the clustering "
            f"depends on: {conflicts}. Not re-mapped: rerun 04 from the re-mapped 03.1 output "
            "(03.2 on 03_Metadata-mapped_pre-processed.h5ad, then 04)."
        )
    lost = _subset_columns_lost(settings, adata, diff)
    if lost:
        raise MetadataError(
            f"Column(s) {lost} are used by clustering.subset but are not in {path} (or empty in every row). "
            "Not re-mapped: add and fill them."
        )
    if diff.empty_after:
        check_empty_values(adata if clustered else None, settings, empty=diff.empty_after)
    if metadata_spec(settings):
        validate(meta, settings, stage="preprocessing", source=path)
    if conflicts:
        msg = (f"Changed column(s) used by the clustering: {conflicts}. "
               "The 04 results made from the old metadata are out of date: rerun 04.")
        warnings.warn(msg, UserWarning, stacklevel=2)
        print("*** WARNING:", msg)

    categorical = [c for c in adata.obs.columns if isinstance(adata.obs[c].dtype, pd.CategoricalDtype)]
    old_cats = {c: list(adata.obs[c].cat.categories) for c in categorical}
    map_metadata(adata, meta, verbose=verbose)
    for c in categorical:
        if c in adata.obs.columns and not isinstance(adata.obs[c].dtype, pd.CategoricalDtype):
            adata.obs[c] = adata.obs[c].astype("category")
            if set(adata.obs[c].cat.categories) == set(old_cats[c]):   # same values: keep order (colours)
                adata.obs[c] = adata.obs[c].cat.reorder_categories(old_cats[c])
    for c in diff.removed_columns:
        if c in adata.obs.columns:
            del adata.obs[c]
    for c in diff.changed_columns:
        colors = f"{c}_colors"
        if colors in adata.uns and (c not in adata.obs.columns or c not in old_cats
                                    or list(adata.obs[c].cat.categories) != old_cats[c]):
            del adata.uns[colors]
    if isinstance(adata.uns.get("PDO_table"), pd.DataFrame):
        _remap_pdo_table(adata, meta, diff)
    if verbose:
        print("Metadata re-mapped:", "no changes." if not diff.has_changes
              else f"{len(diff.changes)} changed value(s) in columns {diff.changed_columns}.")
        if metadata_spec(settings):
            resegment_list(adata)

    log = dict(adata.uns.get("metadata_remap", {}))
    entry = {
        "date": datetime.now().isoformat(timespec="seconds"),
        "path": os.path.abspath(path),
        "md5": _md5(path),
        "changed_regions": {c: np.array(r, dtype=object) for c, r in diff.changed_regions.items()},
        "added_columns": np.array(diff.added_columns, dtype=object),
        "removed_columns": np.array(diff.removed_columns, dtype=object),
    }
    log[f"{len(log) + 1:03d}"] = entry
    adata.uns["metadata_remap"] = log
    return diff


def _remap_pdo_table(adata, meta, diff):
    table = adata.uns["PDO_table"].copy()
    meta_u = meta.drop_duplicates(subset=["unique_region"]).set_index("unique_region")
    key = table["unique_region"].astype(str)
    for c in diff.metadata_columns:
        if c in table.columns or c in diff.added_columns:
            table[c] = key.map(meta_u[c]).to_numpy()
    table = table.drop(columns=[c for c in diff.removed_columns if c in table.columns])
    adata.uns["PDO_table"] = table


def metadata_copy_name(h5ad_path):
    """Name of the metadata copy kept next to an AnnData."""
    name = Path(h5ad_path).name
    if name == PREPROCESSED_H5AD:
        return "metadata_used_03_preprocessing.csv"
    return f"metadata_used_{Path(name).stem}.csv"


def write_remapped(adata, h5ad_path, metadata_path):
    """Write a re-mapped AnnData under its own (canonical) name, keeping the old file.

    The old file becomes ``<name>.before_remap_<YYYYMMDD-HHMM>.h5ad`` (an existing metadata
    copy next to it is renamed the same way), the new file keeps the name, so the next
    notebook reads it unchanged. The metadata file used is copied next to it.
    Returns (new path, backup path, metadata copy).
    """
    h5ad_path = Path(h5ad_path)
    stamp = datetime.now().strftime("%Y%m%d-%H%M")
    backup = h5ad_path.with_name(f"{h5ad_path.stem}.before_remap_{stamp}.h5ad")
    if backup.exists():
        raise FileExistsError(f"{backup} exists already; wait a minute or move it.")
    tmp = h5ad_path.with_name(f"{h5ad_path.stem}.remap_tmp.h5ad")
    adata.write_h5ad(tmp)
    os.replace(h5ad_path, backup)
    os.replace(tmp, h5ad_path)
    copy = h5ad_path.with_name(metadata_copy_name(h5ad_path))
    if copy.exists():
        os.replace(copy, copy.with_name(f"{copy.stem}.before_remap_{stamp}.csv"))
    save_metadata_copy(metadata_path, h5ad_path.parent, copy.name)
    print(f"written:  {h5ad_path}\nold file: {backup}\nmetadata: {copy}")
    return h5ad_path, backup, copy
