"""Tests for phenalizer/metadata_sheet.py: template update, per-TMA worksheet, merge into metadata.csv.

Synthetic offsets, master and worksheets only.

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_metadata_sheet.py
"""
import datetime
import os
import subprocess
import sys
import tempfile
import unittest

import pandas as pd

from phenalizer import metadata_sheet as ms
from phenalizer.metadata import read_metadata

HERE = os.path.dirname(os.path.abspath(__file__))
SLIDE5 = "20260803_101X_ABC_HMB_bleach45minx2_TMA5_Scan1.er"
SLIDE10 = "20261001_Final run_TMA10_Scan1.er"        # a space in the stem
NOW = datetime.datetime(2026, 12, 1, 14, 30)


def offsets(folder, stem, region_ids):
    rows = [dict(region=f"{stem}_reg{r:03d}", region_id=r, x=100 * r, y=50, w=10, h=20, n_px=1, n_parts=1,
                 largest_part=1.0, flags="") for r in region_ids]
    path = os.path.join(folder, stem + ms.OFFSETS_SUFFIX)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def csv(path, rows, sep=","):
    pd.DataFrame(rows).to_csv(path, index=False, sep=sep)
    return path


def read(path):
    with open(path) as f:
        return f.read()


def text(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False, sep=None, engine="python")


class SheetTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.crops = os.path.join(self.d, "01_tissue_extract")
        os.makedirs(self.crops)
        self.off5 = offsets(self.crops, SLIDE5, [1, 2, 3])
        self.off10 = offsets(self.crops, SLIDE10, [1, 2])
        self.master = os.path.join(self.d, "metadata.csv")
        self.tpl = os.path.join(self.d, "metadata_template.csv")
        # master as a user keeps it: no unique_region/tma, a biological column, region unpadded, TMA5 reg003 missing
        csv(self.master, [
            dict(qptiff_file=SLIDE5, region="1", sample="P01", tissue_type="colon", region_type=""),
            dict(qptiff_file=SLIDE5, region="2", sample="", tissue_type="", region_type="data"),
            dict(qptiff_file=SLIDE10, region="1", sample="P09", tissue_type="ileum", region_type="data"),
        ])

    def tearDown(self):
        self.tmp.cleanup()

    # ---------------------------------------------------------------- a) template
    def test_template_written_then_updated_never_replaced(self):
        note = ms.update_template([self.off5], self.tpl)
        self.assertIn("written, 3 regions", note)
        t = text(self.tpl)
        t.loc[0, "tissue_type"] = "colon"                     # someone filled a value in the template
        t.to_csv(self.tpl, index=False)
        note = ms.update_template(ms.offsets_files(self.crops), self.tpl)     # TMA10 extracted later
        self.assertIn("2 regions and 0 columns added", note)
        t = text(self.tpl)
        self.assertEqual(len(t), 5)
        self.assertEqual(t.tma.tolist(), ["TMA5"] * 3 + ["TMA10"] * 2)
        self.assertEqual(t.loc[0, "tissue_type"], "colon")    # kept
        self.assertIn("unchanged", ms.update_template(ms.offsets_files(self.crops), self.tpl))

    def test_template_never_metadata_csv(self):
        with self.assertRaises(ValueError):
            ms.write(ms.template([self.off5]), self.master, force=True)

    def test_offsets_files_first_folder_wins(self):
        stage = os.path.join(self.d, "stage")
        os.makedirs(stage)
        p = offsets(stage, SLIDE5, [1, 2, 3, 4])
        got = ms.offsets_files(stage, self.crops, None)
        self.assertEqual(sorted(map(os.path.basename, got)), sorted([SLIDE5 + ms.OFFSETS_SUFFIX, SLIDE10 + ms.OFFSETS_SUFFIX]))
        self.assertIn(p, got)

    # ---------------------------------------------------------------- b) worksheet
    def test_worksheet_from_master(self):
        ws, note = ms.worksheet(SLIDE5, self.off5, self.master, self.tpl)
        self.assertEqual(ws.unique_region.tolist(), [f"{SLIDE5}_reg00{i}" for i in (1, 2, 3)])
        self.assertEqual(list(ws.columns), ["qptiff_file", "region", "unique_region", "sample", "tissue_type",
                                            "region_type", "seg_category"])   # master columns, then missing template ones
        self.assertEqual(ws.loc[0, "sample"], "P01")
        self.assertEqual(ws.loc[2, "sample"], "")            # reg003 not in the master: added empty
        self.assertIn("master", note)
        self.assertIn("1 added from the offsets", note)
        self.assertNotIn(SLIDE10, set(ws.qptiff_file))

    def test_worksheet_from_template_without_master(self):
        os.remove(self.master)
        ms.update_template(ms.offsets_files(self.crops), self.tpl)
        ws, note = ms.worksheet(SLIDE10, self.off10, self.master, self.tpl)
        self.assertEqual(len(ws), 2)
        self.assertIn("template", note)
        self.assertNotIn("tma", ws.columns)
        os.remove(self.tpl)
        ws, note = ms.worksheet(SLIDE10, self.off10, self.master, self.tpl)
        self.assertIn("offsets", note)
        self.assertEqual(list(ws.columns[3:]), ms.DEFAULT_COLUMNS)

    # ---------------------------------------------------------------- c) merge
    def filled_sheet(self):
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master, self.tpl)
        ws.loc[0, "tissue_type"] = "stomach"        # master has colon: conflict, master kept
        ws.loc[1, "tissue_type"] = "colon"          # master empty: filled
        ws.loc[1, "region_type"] = "data"           # same as master: nothing
        ws.loc[2, "region_type"] = "control"        # new region: added row, filled
        ws["donor_age"] = ["", "54", ""]            # new column
        path = os.path.join(self.d, "TMA5_metadata.csv")
        ws.to_csv(path, index=False, sep=";")       # Excel, German locale
        return path

    def test_merge_fills_adds_never_overwrites(self):
        before = read(self.master)
        r = ms.merge_upload(self.master, self.filled_sheet(), SLIDE5, "TMA5", self.tpl, now=NOW)
        self.assertEqual((r["filled"], r["conflicts"], r["added_columns"], r["added_rows"]), (3, 1, 2, 1))
        self.assertEqual(r["backup"], self.master + ".bak_20261201-1430")
        self.assertEqual(read(r["backup"]), before)                # backup = the old master
        m = text(self.master)
        self.assertEqual(list(m.columns), ["qptiff_file", "region", "sample", "tissue_type", "region_type",
                                           "seg_category", "donor_age"])  # no unique_region added
        row = {k: m[m.region == k].iloc[0] for k in ("1", "2", "3")}
        self.assertEqual(row["1"].tissue_type, "colon")                   # conflict: master value kept
        self.assertEqual(row["2"].tissue_type, "colon")
        self.assertEqual(row["2"].donor_age, "54")
        self.assertEqual(row["3"].region_type, "control")
        self.assertEqual(m[m.qptiff_file == SLIDE10].iloc[0]["sample"], "P09")  # other slides untouched
        rep = text(r["report"])
        self.assertEqual(os.path.basename(r["report"]), "metadata_merge_TMA5_20261201-1430.csv")
        c = rep[rep.action == "conflict"].iloc[0]
        self.assertEqual((c.column, c.master_value, c.upload_value), ("tissue_type", "colon", "stomach"))
        self.assertEqual(sorted(rep[rep.action == "added_column"].column), ["donor_age", "seg_category"])
        meta = read_metadata(self.master)                                 # the pipeline still reads it
        self.assertEqual(len(meta), 4)

    def test_merge_again_changes_nothing(self):
        up = self.filled_sheet()
        ms.merge_upload(self.master, up, SLIDE5, "TMA5", self.tpl, now=NOW)
        after = read(self.master)
        r = ms.merge_upload(self.master, up, SLIDE5, "TMA5", self.tpl, now=NOW)
        self.assertEqual((r["filled"], r["added_columns"], r["added_rows"]), (0, 0, 0))
        self.assertEqual(r["conflicts"], 1)                               # still reported
        self.assertFalse(r["master_written"])
        self.assertIsNone(r["backup"])
        self.assertEqual(read(self.master), after)
        self.assertTrue(r["report"].endswith("_20261201-1430_2.csv"))     # first report not overwritten

    def test_bad_upload_writes_nothing(self):
        before = read(self.master)
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master, self.tpl)
        ws.loc[0, "region_type"] = "tumour"
        bad = os.path.join(self.d, "TMA5_metadata.csv")
        ws.to_csv(bad, index=False)
        with self.assertRaises(ms.SheetError):
            ms.merge_upload(self.master, bad, SLIDE5, "TMA5", self.tpl, now=NOW)
        ws.loc[0, "region_type"] = "data"
        ws.loc[1, "qptiff_file"] = SLIDE10                                # a row of another slide
        ws.loc[1, "unique_region"] = f"{SLIDE10}_reg002"
        ws.to_csv(bad, index=False)
        with self.assertRaises(ms.SheetError):
            ms.merge_upload(self.master, bad, SLIDE5, "TMA5", self.tpl, now=NOW)
        self.assertEqual(read(self.master), before)
        self.assertEqual([f for f in os.listdir(self.d) if "bak_" in f or "merge_" in f], [])

    def test_first_master_from_template(self):
        os.remove(self.master)
        ms.update_template(ms.offsets_files(self.crops), self.tpl)
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master, self.tpl)
        ws.loc[0, "tissue_type"] = "colon"
        up = os.path.join(self.d, "TMA5_metadata.csv")
        ws.to_csv(up, index=False)
        r = ms.merge_upload(self.master, up, SLIDE5, "TMA5", self.tpl, now=NOW)
        self.assertIsNone(r["backup"])
        m = text(self.master)
        self.assertEqual(len(m), 5)                                       # all slides of the template
        self.assertNotIn("unique_region", m.columns)
        self.assertEqual(m.loc[0, "tissue_type"], "colon")

    def test_cli_exit_codes(self):
        tool = os.path.join(HERE, "..", "tools", "metadata_sheet.py")
        out = os.path.join(self.d, "dl", "TMA5_metadata.csv")
        base = [sys.executable, tool, "--tma", "TMA5", "--crops", self.crops, "--master", self.master, "--template", self.tpl]
        p = subprocess.run([base[0], tool, "worksheet"] + base[2:] + ["--out", out], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertEqual(len(text(out)), 3)
        p = subprocess.run([base[0], tool, "merge"] + base[2:] + ["--upload", self.filled_sheet()], capture_output=True, text=True)
        self.assertEqual(p.returncode, 1, p.stdout + p.stderr)            # 1 conflict
        self.assertIn("CONFLICTS", p.stdout)


if __name__ == "__main__":
    unittest.main()
