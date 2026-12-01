"""Tests for the live metadata.csv (phenalizer/metadata_sheet.py) and what 03.1/03.2 make of it.

Synthetic offsets, masters, worksheets and AnnData only.

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_metadata_sheet.py
"""
import datetime
import fcntl
import json
import os
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd

from phenalizer import metadata_sheet as ms
from phenalizer.metadata import (MetadataError, check_empty_values, diff_metadata, map_metadata, preview_remap,
                                 read_metadata, remap_metadata)

HERE = os.path.dirname(os.path.abspath(__file__))
SLIDE5 = "20260803_101X_ABC_HMB_bleach45minx2_TMA5_Scan1.er"
SLIDE10 = "20261001_Final run_TMA10_Scan1.er"        # a space in the stem
NOW = datetime.datetime(2026, 12, 1, 14, 30)
LATER = datetime.datetime(2026, 12, 2, 9, 0)


def offsets(folder, stem, region_ids, shift=0):
    rows = [dict(region=f"{stem}_reg{r:03d}", region_id=r, x=100 * r + shift, y=50, w=10, h=20, n_px=1, n_parts=1,
                 largest_part=1.0, flags="") for r in region_ids]
    path = os.path.join(folder, stem + ms.OFFSETS_SUFFIX)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def read(path):
    with open(path) as f:
        return f.read()


def text(path):
    return ms.read_sheet(path)[0]


def adata_for(regions, n=2):
    obs = pd.DataFrame({"unique_region": [r for r in regions for _ in range(n)]})
    obs.index = [f"c{i}" for i in range(len(obs))]
    return ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs)


def settings_with(subset=None):
    return {"clustering": {"subset": subset or {}, "exclude": {}, "normalisation": {"method": "none", "scope": "all"}}}


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        self.crops = os.path.join(self.root, "01_tissue_extract")
        os.makedirs(self.crops)
        self.off5 = offsets(self.crops, SLIDE5, [1, 2, 3])
        self.master = os.path.join(self.root, ms.MASTER_NAME)

    def tearDown(self):
        self.tmp.cleanup()

    def files(self, part):
        return sorted(f for f in os.listdir(self.root) if part in f)


class MasterTest(Base):
    def test_fresh_project(self):
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        self.assertTrue(r["master_written"])
        self.assertIsNone(r["backup"])                                   # nothing to back up yet
        m = text(self.master)
        self.assertEqual(list(m.columns), ["qptiff_file", "region", "unique_region"] + ms.DEFAULT_COLUMNS)
        self.assertEqual(m.region.tolist(), ["1", "2", "3"])
        self.assertTrue((m[ms.DEFAULT_COLUMNS] == "").all().all())
        side = pd.read_csv(os.path.join(self.root, ms.REGIONS_NAME))
        self.assertEqual(side.x.tolist(), [100, 200, 300])
        with open(os.path.join(self.root, ms.ORIGIN_NAME)) as f:
            org = json.load(f)
        self.assertEqual((org["sep"], org["encoding"]), (",", "utf-8"))
        self.assertEqual(os.path.basename(r["report"]), "metadata_merge_01_20261201-1430.csv")
        rep = pd.read_csv(r["report"], dtype=str, keep_default_na=False)
        self.assertEqual((rep.action == "added_row").sum(), 3)
        meta = read_metadata(self.master)                                # 03.1 reads it, managed columns kept
        self.assertEqual(list(meta.columns), ["qptiff_file", "region", "unique_region"] + ms.DEFAULT_COLUMNS)

    def test_second_run_adds_one_row_keeps_values(self):
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        m = text(self.master)
        m.loc[0, "tissue_type"] = "colon"                                # filled by hand
        m["sample"] = ["P1", "", ""]
        m.to_csv(self.master, index=False)
        offsets(self.crops, SLIDE5, [1, 2, 3, 4])
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)
        self.assertIn("1 regions and 0 columns added", r["note"])
        self.assertEqual(r["backup"], self.master + ".bak_20261202-0900")
        m = text(self.master)
        self.assertEqual(len(m), 4)
        self.assertEqual((m.loc[0, "tissue_type"], m.loc[0, "sample"]), ("colon", "P1"))
        self.assertEqual(m.loc[3, "unique_region"], f"{SLIDE5}_reg004")
        self.assertEqual(len(pd.read_csv(os.path.join(self.root, ms.REGIONS_NAME))), 4)
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)   # nothing new
        self.assertFalse(r["master_written"])
        self.assertIn("unchanged", r["note"])

    def test_renumbered_region_stops(self):
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        before = read(self.master)
        offsets(self.crops, SLIDE5, [1, 2, 3], shift=7)                   # same numbers, other boxes
        with self.assertRaises(ms.SheetError) as e:
            ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)
        self.assertIn("reg001", str(e.exception))
        self.assertEqual(read(self.master), before)
        with self.assertRaises(ms.SheetError):                           # prepare stops too
            ms.worksheet(SLIDE5, self.off5, self.master)

    def test_hand_made_master_untouched(self):
        pd.DataFrame([dict(qptiff_file=SLIDE5, region=1, condition="a")]).to_csv(self.master, index=False, sep=";")
        before = read(self.master)
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        self.assertFalse(r["master_written"])
        self.assertEqual(r["missing"], [f"{SLIDE5}_reg002", f"{SLIDE5}_reg003"])
        self.assertIn("not touched", r["note"])
        self.assertEqual(read(self.master), before)
        self.assertEqual(self.files("metadata_"), [])                     # no sidecar, origin, report

    def test_lost_master_stops(self):
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        os.remove(self.master)
        with self.assertRaises(ms.SheetError):
            ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)

    def test_legacy_template_values_taken_over(self):
        t = ms.template([self.off5])
        t.loc[1, "region_type"] = "control"
        t.to_csv(os.path.join(self.root, ms.LEGACY_TEMPLATE), index=False)
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        self.assertEqual(text(self.master).loc[1, "region_type"], "control")
        self.assertNotIn("tma", text(self.master).columns)
        self.assertIn("no longer used", r["note"])

    def test_excel_saved_master_kept_in_its_format(self):
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        m = text(self.master)
        m.loc[0, "tissue_type"] = "Magen"
        m.to_csv(self.master, index=False, sep=";", encoding="utf-8-sig")  # German Excel, CSV UTF-8
        self.assertTrue(any("separator" in p for p in ms.check(self.master)))
        self.assertEqual(read_metadata(self.master).loc[0, "tissue_type"], "Magen")
        offsets(self.crops, SLIDE5, [1, 2, 3, 4])
        r = ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)
        self.assertIn("kept as it is now", r["note"])
        with open(self.master, "rb") as f:
            raw = f.read()
        self.assertTrue(raw.startswith(b"\xef\xbb\xbf"))
        self.assertIn(b";", raw.splitlines()[0])
        self.assertEqual(ms.check(self.master), [])                      # the new format is recorded now

    def test_cp1252_and_dates(self):
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        m = text(self.master)
        m.loc[0, "tissue_type"] = "Mägen"
        m.loc[1, "region"] = "02.01.2026"                                 # Excel made a date of it
        m.to_csv(self.master, index=False, sep=";", encoding="cp1252")
        problems = ms.check(self.master)
        self.assertTrue(any("not a plain whole number" in p for p in problems), problems)
        m.loc[1, "region"] = "2"
        m.to_csv(self.master, index=False, sep=";", encoding="cp1252")
        self.assertEqual(read_metadata(self.master).loc[0, "tissue_type"], "Mägen")

    def test_never_writes_metadata_csv_by_write(self):
        with self.assertRaises(ValueError):
            ms.write(ms.template([self.off5]), self.master, force=True)


class WriterTest(Base):
    def setUp(self):
        super().setUp()
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)

    def test_lock_busy(self):
        with open(self.master + ".lock", "w") as fh:
            fcntl.flock(fh, fcntl.LOCK_EX)
            offsets(self.crops, SLIDE5, [1, 2, 3, 4])
            with self.assertRaises(ms.SheetError) as e:
                ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)
            self.assertIn("another job", str(e.exception))

    def test_open_in_excel(self):
        open(os.path.join(self.root, "~$metadata.csv"), "w").close()
        offsets(self.crops, SLIDE5, [1, 2, 3, 4])
        with self.assertRaises(ms.SheetError):
            ms.update_master(self.root, ms.offsets_files(self.crops), now=LATER)

    def test_changed_while_running(self):
        seen = ms._stat(self.master)
        with open(self.master, "a") as f:                                 # someone saves meanwhile
            f.write(f"{SLIDE5},9,{SLIDE5}_reg009,,,\n")
        after = read(self.master)
        with self.assertRaises(ms.SheetError):
            ms._write_master(self.master, text(self.master), ",", "utf-8", "x", seen)
        self.assertEqual(read(self.master), after)
        self.assertFalse(os.path.exists(self.master + ".part"))


class UploadTest(Base):
    def setUp(self):
        super().setUp()
        offsets(self.crops, SLIDE10, [1, 2])
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        m = text(self.master)
        m.loc[0, "tissue_type"] = "colon"
        m.loc[1, "region_type"] = "data"
        m.to_csv(self.master, index=False)

    def filled_sheet(self):
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master)
        ws.loc[0, "tissue_type"] = "stomach"        # master has colon: conflict, master kept
        ws.loc[1, "tissue_type"] = "colon"          # master empty: filled
        ws.loc[1, "region_type"] = "data"           # same as master: nothing
        ws.loc[2, "region_type"] = "control"        # filled
        ws["donor_age"] = ["", "54", ""]            # new column
        path = os.path.join(self.root, "TMA5_metadata.csv")
        ws.to_csv(path, index=False, sep=";", encoding="utf-8-sig")       # Excel, German locale, with BOM
        return path

    def test_worksheet_is_the_slides_rows(self):
        ws, note = ms.worksheet(SLIDE5, self.off5, self.master)
        self.assertEqual(ws.unique_region.tolist(), [f"{SLIDE5}_reg00{i}" for i in (1, 2, 3)])
        self.assertEqual(ws.loc[0, "tissue_type"], "colon")
        self.assertNotIn(SLIDE10, set(ws.qptiff_file))

    def test_merge_fills_adds_never_overwrites(self):
        r = ms.merge_upload(self.master, self.filled_sheet(), SLIDE5, "TMA5", self.off5, now=LATER)
        self.assertEqual((r["filled"], r["conflicts"], r["added_columns"], r["added_rows"]), (3, 1, 1, 0))
        self.assertEqual(r["backup"], self.master + ".bak_20261202-0900")
        m = text(self.master)
        self.assertEqual(m.loc[0, "tissue_type"], "colon")
        self.assertEqual((m.loc[1, "tissue_type"], m.loc[1, "donor_age"]), ("colon", "54"))
        self.assertEqual(m.loc[2, "region_type"], "control")
        rep = pd.read_csv(r["report"], dtype=str, keep_default_na=False)
        c = rep[rep.action == "conflict"].iloc[0]
        self.assertEqual((c.column, c.master_value, c.upload_value), ("tissue_type", "colon", "stomach"))
        again = ms.merge_upload(self.master, self.filled_sheet(), SLIDE5, "TMA5", self.off5, now=LATER)
        self.assertFalse(again["master_written"])
        self.assertTrue(again["report"].endswith("_20261202-0900_2.csv"))

    def test_bad_upload_writes_nothing(self):
        before = read(self.master)
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master)
        ws.loc[0, "region_type"] = "tumour"
        bad = os.path.join(self.root, "TMA5_metadata.csv")
        ws.to_csv(bad, index=False)
        with self.assertRaises(ms.SheetError):
            ms.merge_upload(self.master, bad, SLIDE5, "TMA5", self.off5, now=LATER)
        self.assertEqual(read(self.master), before)
        self.assertEqual(self.files("bak_"), [])

    def test_cli(self):
        tool = os.path.join(HERE, "..", "tools", "metadata_sheet.py")
        base = [sys.executable, tool]
        common = ["--crops", self.crops, "--root", self.root]
        out = os.path.join(self.root, "dl", "TMA5_metadata.csv")
        p = subprocess.run(base + ["worksheet", "--tma", "TMA5", "--out", out] + common, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        p = subprocess.run(base + ["merge", "--tma", "TMA5", "--upload", self.filled_sheet()] + common,
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 1, p.stdout + p.stderr)            # 1 conflict
        self.assertIn("CONFLICTS", p.stdout)
        p = subprocess.run(base + ["master"] + common, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn("unchanged", p.stdout)


class PipelineTest(Base):
    """What 03.1 and 03.2 make of a master written by 01."""

    def setUp(self):
        super().setUp()
        ms.update_master(self.root, ms.offsets_files(self.crops), now=NOW)
        self.regions = [f"{SLIDE5}_reg00{i}" for i in (1, 2, 3)]

    def mapped(self):
        a = adata_for(self.regions)
        map_metadata(a, read_metadata(self.master), verbose=False)
        return a

    def test_empty_managed_columns_survive(self):
        a = self.mapped()
        self.assertEqual(list(a.uns["metadata_columns"]), ms.DEFAULT_COLUMNS)
        m = text(self.master)
        m.loc[0, "tissue_type"] = "colon"
        m.to_csv(self.master, index=False)
        d = diff_metadata(a, self.master)
        self.assertEqual(d.added_columns, [])                             # not "added": a change empty -> value
        self.assertEqual(d.changes[["column", "unique_region", "old", "new"]].values.tolist(),
                         [["tissue_type", self.regions[0], "<empty>", "colon"]])

    def test_all_empty_subset_column_stops_03_1(self):
        a = self.mapped()
        with self.assertRaises(MetadataError):
            check_empty_values(a, settings_with({"region_type": ["data"]}))
        check_empty_values(a, settings_with())                            # no subset: only a warning

    def test_dropped_subset_column_stops(self):
        m = text(self.master)
        m["condition"] = ""                                               # not managed: dropped when all empty
        m.to_csv(self.master, index=False)
        a = self.mapped()
        self.assertNotIn("condition", a.obs.columns)
        with self.assertRaises(MetadataError) as e:
            check_empty_values(a, settings_with({"condition": ["x"]}))
        self.assertIn("not in the data", str(e.exception))
        diff, stop = preview_remap(a, self.master, settings_with({"condition": ["x"]}))
        self.assertTrue(any("condition" in s for s in stop))
        with self.assertRaises(MetadataError):
            remap_metadata(a, self.master, settings_with({"condition": ["x"]}), verbose=False)

    def test_added_label_column_on_clustered_file(self):
        a = self.mapped()
        a.obs["flowSOM_1"] = "1"                                          # a clustered (04) file
        a.uns["cluster_subset"] = {}
        m = text(self.master)
        m["donor"] = ["d1", "d2", "d3"]
        m.to_csv(self.master, index=False)
        diff = remap_metadata(a, self.master, settings_with(), verbose=False)
        self.assertEqual(diff.added_columns, ["donor"])
        self.assertEqual(a.obs["donor"].iloc[0], "d1")
        m["region_type"] = ["data", "data", "control"]                    # used by the subset: rerun 04
        m.to_csv(self.master, index=False)
        a.uns["cluster_subset"] = {"region_type": ["data"]}
        with self.assertRaises(MetadataError):
            remap_metadata(a, self.master, settings_with({"region_type": ["data"]}), verbose=False)

    def test_unique_region_mismatch_warns_not_used(self):
        m = text(self.master)
        m.loc[0, "unique_region"] = "TYPO_reg001"
        m.to_csv(self.master, index=False)
        meta = read_metadata(self.master)
        self.assertEqual(meta.loc[0, "unique_region"], self.regions[0])
        self.assertTrue(any("TYPO" in p for p in ms.check(self.master)))


if __name__ == "__main__":
    unittest.main()
