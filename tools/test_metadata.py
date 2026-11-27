#!/usr/bin/env python3
"""Self-test of phenalizer/metadata.py on a small made-up AnnData. Reads and writes only a temp folder.

    python tools/test_metadata.py        (spacec environment; ends with "ALL OK")
"""
import os
import sys
import tempfile
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

TMP = Path(tempfile.mkdtemp(prefix="phenalizer_metadata_test_"))
SETTINGS = TMP / "settings.yaml"
SETTINGS.write_text("clustering:\n  subset: {tissue_type: [PDO]}\n  normalisation: {method: zscore, scope: cancer_type}\n")
os.environ["PHENALIZER_SETTINGS"] = str(SETTINGS)

from phenalizer.metadata import (  # noqa: E402
    MetadataError, check_empty_values, diff_metadata, map_metadata, preview_remap, read_metadata,
    remap_metadata, write_remapped,
)
from phenalizer.preprocessing import read_metadata_csv_auto  # noqa: E402
from phenalizer.settings import Settings  # noqa: E402

settings = Settings(SETTINGS)
SLIDE = "slideA.er"
ROWS = [  # region, sample_name, cancer_type, passage, tissue_type
    (1, "s1", "intestinal", 2, "PDO"),
    (2, "s2", "gastric", 3, "PDO"),
    (3, "s3", None, None, "section"),
]


def csv(name, rows, sep=";", extra=None):
    df = pd.DataFrame(rows, columns=["region", "sample_name", "cancer_type", "passage", "tissue_type"])
    df.insert(0, "qptiff_file", SLIDE)
    if extra:
        for k, v in extra.items():
            df[k] = v
    path = TMP / name
    df.to_csv(path, sep=sep, index=False)
    return path


def make_adata(meta_path):
    n = [5, 4, 3]
    obs = pd.DataFrame({
        "unique_region": np.repeat([f"{SLIDE}_reg{r:03d}" for r, *_ in ROWS], n),
        "DAPI": np.arange(sum(n), dtype=float),
    })
    obs.index = [f"{u}_{i}" for i, u in enumerate(obs["unique_region"])]
    a = ad.AnnData(X=np.random.default_rng(0).normal(size=(sum(n), 3)), obs=obs)
    map_metadata(a, read_metadata(meta_path), verbose=False)
    path = TMP / "03_Metadata-mapped_pre-processed.h5ad"
    a.write_h5ad(path)       # as 03.1 does: strings become categoricals
    return ad.read_h5ad(path), path


def check(cond, what):
    if not cond:
        raise AssertionError(what)
    print("ok  ", what)


def main():
    warnings.simplefilter("ignore")
    base = csv("metadata.csv", ROWS)

    # reading: comma or semicolon, region padded, alias, idempotent
    m = read_metadata(base)
    check(list(m["unique_region"]) == [f"{SLIDE}_reg00{i}" for i in (1, 2, 3)], "read_metadata pads region, adds unique_region")
    check(read_metadata(csv("comma.csv", ROWS, sep=",")).equals(m), "comma and semicolon files read the same")
    check(read_metadata_csv_auto is read_metadata, "read_metadata_csv_auto is an alias")

    adata, h5ad = make_adata(base)
    obs0 = adata.obs.copy()

    # (a) unchanged metadata: no changes, obs identical
    d = diff_metadata(adata, base)
    check(not d.has_changes and len(d.changes) == 0, "unchanged metadata: no changes reported")
    remap_metadata(adata, base, verbose=False)
    pd.testing.assert_frame_equal(adata.obs, obs0)
    check(True, "unchanged metadata: obs identical after remap (dtypes included)")
    check(list(adata.uns["metadata_remap"]) == ["001"], "remap logged in uns['metadata_remap']")

    # label change + added + removed column; empty counts as a value
    rows = [list(r) for r in ROWS]
    rows[0][1] = "s1_new"
    rows[2][2] = "colon"                              # empty -> value
    changed = csv("changed.csv", rows, extra={"batch": ["b1", "b1", "b2"]})
    d = diff_metadata(adata, changed)
    pairs = set(zip(d.changes["column"], d.changes["unique_region"], d.changes["old"], d.changes["new"]))
    check((("sample_name", f"{SLIDE}_reg001", "s1", "s1_new")) in pairs, "diff: changed label old -> new")
    check((("cancer_type", f"{SLIDE}_reg003", "<empty>", "colon")) in pairs, "diff: empty -> value is a change")
    check(d.added_columns == ["batch"] and d.removed_columns == [], "diff: added column found")
    check(adata.obs.equals(obs0), "diff_metadata changes nothing")
    removed = TMP / "removed.csv"
    pd.read_csv(base, sep=";").drop(columns=["passage"]).to_csv(removed, sep=";", index=False)
    check(diff_metadata(adata, removed).removed_columns == ["passage"], "diff: removed column found")

    # missing region / extra metadata row
    extra_row = csv("extra.csv", ROWS[:2] + [(9, "s9", "x", 1, "PDO")])
    d = diff_metadata(adata, extra_row)
    check(list(d.regions_without_metadata) == [f"{SLIDE}_reg003"], "diff: region without a metadata row")
    check(d.metadata_without_region == [f"{SLIDE}_reg009"], "diff: metadata row without a region")

    # 03.1 output: change in a scope column warns (rerun 04), is applied, keeps categoricals
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        remap_metadata(adata, changed, settings, verbose=False)
    check(any("rerun 04" in str(x.message) for x in w), "03.1 output: changed clustering column warns 'rerun 04'")
    check(adata.obs.loc[adata.obs.unique_region == f"{SLIDE}_reg001", "sample_name"].eq("s1_new").all(), "remap applied")
    check(isinstance(adata.obs["sample_name"].dtype, pd.CategoricalDtype), "categorical columns stay categorical")
    check(set(adata.uns["metadata_remap"]["002"]["changed_regions"]) == {"sample_name", "cancer_type", "batch"},
          "log lists changed regions per column")

    # empty value in a clustering.subset column stops; elsewhere only warns
    rows = [list(r) for r in ROWS]
    rows[1][4] = None
    empty_subset = csv("empty_subset.csv", rows)
    try:
        remap_metadata(adata, empty_subset, settings, verbose=False)
        check(False, "empty subset column stops")
    except MetadataError:
        check(True, "empty clustering.subset column stops the remap")
    check(f"{SLIDE}_reg003" in check_empty_values(adata, None), "empty values elsewhere only listed")

    # write: canonical name kept, old file renamed, metadata copy
    new, backup, copy = write_remapped(adata, h5ad, changed)
    check(new == h5ad and backup.exists() and ".before_remap_" in backup.name, "write_remapped renames the old file")
    check(copy.name == "metadata_used_03_preprocessing.csv" and copy.exists(), "metadata copy written")
    check(list(ad.read_h5ad(h5ad).uns["metadata_remap"]) == ["001", "002"], "log survives writing")

    # clustered file: label change allowed, subset change / region entering the subset refused
    cl = adata[adata.obs["tissue_type"] == "PDO"].copy()
    cl.uns["cluster_subset"] = {"tissue_type": np.array(["PDO"], dtype=object)}
    cl.uns["normalisation"] = {"method": "zscore", "scope": "all", "exclude": {}}
    cl.obs["flowSOM_1.5"] = pd.Categorical(["0"] * cl.n_obs)
    rows = [list(r) for r in ROWS]
    rows[0][1] = "s1_new"
    rows[2][2] = "colon"
    label = csv("label.csv", rows)
    remap_metadata(cl, label, verbose=False)
    check(True, "clustered: label-only change applied")
    for name, idx, value, what in (("sub.csv", 1, "section", "subset column changed"),
                                   ("enter.csv", 2, "PDO", "region would enter the subset")):
        rows2 = [list(r) for r in rows]
        rows2[idx][4] = value
        path = csv(name, rows2)
        _, stop = preview_remap(cl, path)
        try:
            remap_metadata(cl, path, verbose=False)
            check(False, f"clustered refuses: {what}")
        except MetadataError as err:
            check("rerun 04 from the re-mapped 03.1 output" in str(err) and stop, f"clustered refuses: {what}")

    print("\nALL OK")


if __name__ == "__main__":
    try:
        main()
    finally:
        import shutil
        shutil.rmtree(TMP, ignore_errors=True)
