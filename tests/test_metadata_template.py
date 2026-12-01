"""Tests for tools/make_metadata_template.py on synthetic offsets files.

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_metadata_template.py
"""
import importlib.util
import os
import tempfile
import unittest

import pandas as pd

from phenalizer.metadata import read_metadata

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("make_metadata_template",
                                               os.path.join(HERE, "..", "tools", "make_metadata_template.py"))
mmt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mmt)

SLIDE5 = "20260803_101X_ABC_HMB_bleach45minx2_TMA5_Scan1.er"
SLIDE10 = "20261001_Final run_TMA10_Scan1.er"        # a space in the stem, as in some qptiff names


def offsets(folder, stem, region_ids):
    rows = [dict(region=f"{stem}_reg{r:03d}", region_id=r, x=100 * r, y=50, w=10, h=20, n_px=1, n_parts=1,
                 largest_part=1.0, flags="") for r in region_ids]
    path = os.path.join(folder, stem + mmt.OFFSETS_SUFFIX)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


class TemplateTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.paths = [offsets(self.d, SLIDE10, [2, 1]), offsets(self.d, SLIDE5, [1, 2, 16, 44])]

    def tearDown(self):
        self.tmp.cleanup()

    def test_rows_and_order(self):
        df = mmt.template(self.paths)
        self.assertEqual(list(df.columns[:4]), ["qptiff_file", "region", "unique_region", "tma"])
        self.assertEqual(list(df.columns[4:]), mmt.DEFAULT_COLUMNS)
        self.assertEqual(df.tma.tolist(), ["TMA5"] * 4 + ["TMA10"] * 2)      # numeric TMA order, not text order
        self.assertEqual(df.region.tolist(), [1, 2, 16, 44, 1, 2])
        self.assertEqual(df.loc[4, "qptiff_file"], SLIDE10)                    # space kept
        self.assertTrue((df[mmt.DEFAULT_COLUMNS] == "").all().all())

    def test_only(self):
        df = mmt.template(self.paths, only=["TMA5"])
        self.assertEqual(set(df.tma), {"TMA5"})
        self.assertEqual(len(df), 4)
        with self.assertRaises(ValueError):
            mmt.template(self.paths, only=["TMA7"])

    def test_read_metadata_reads_it(self):
        out = os.path.join(self.d, "metadata_template.csv")
        mmt.write(mmt.template(self.paths), out)
        meta = read_metadata(out)
        self.assertEqual(meta.region.tolist(), ["001", "002", "016", "044", "001", "002"])
        # unique_region computed by read_metadata = the one in the offsets files (= QuPath image names)
        expected = pd.concat([pd.read_csv(p) for p in self.paths]).region
        self.assertEqual(sorted(meta.unique_region), sorted(expected))
        # the managed columns are kept by read_metadata even when empty (2026-12-01); filled, they are read
        self.assertIn("tissue_type", meta.columns)
        self.assertTrue(meta["tissue_type"].isna().all())
        t = pd.read_csv(out, dtype=str, keep_default_na=False)
        t.loc[0, "tissue_type"] = "mucosa"
        t.to_csv(out, index=False)
        self.assertEqual(read_metadata(out).loc[0, "tissue_type"], "mucosa")

    def test_semicolon_after_excel(self):
        out = os.path.join(self.d, "metadata_template.csv")
        mmt.template(self.paths).to_csv(out, index=False, sep=";")             # Excel in German locale
        self.assertEqual(len(read_metadata(out)), 6)

    def test_never_metadata_csv_never_overwrite(self):
        df = mmt.template(self.paths)
        with self.assertRaises(ValueError):
            mmt.write(df, os.path.join(self.d, "metadata.csv"))
        out = os.path.join(self.d, "metadata_template.csv")
        mmt.write(df, out)
        with self.assertRaises(FileExistsError):
            mmt.write(df, out)
        mmt.write(df, out, force=True)

    def test_columns_and_check(self):
        self.assertEqual(mmt.DEFAULT_COLUMNS, ["tissue_type", "seg_category", "region_type"])
        out = os.path.join(self.d, "metadata_template.csv")
        mmt.write(mmt.template(self.paths), out)
        self.assertEqual(mmt.check(out), [])                                    # empty is fine
        t = pd.read_csv(out, dtype=str, keep_default_na=False)
        t.loc[0, "region_type"] = "control"
        t.loc[1, "region_type"] = "tumour"
        t.loc[2, "tissue_type"] = "colon"
        t.to_csv(out, index=False)
        problems = mmt.check(out)
        self.assertEqual(len(problems), 1)
        self.assertIn("tumour", problems[0])
        meta = read_metadata(out)
        self.assertEqual(meta.loc[0, "region_type"], "control")
        self.assertEqual(meta.loc[2, "tissue_type"], "colon")
        t.loc[1, "region_type"] = "data"
        t.loc[3, "unique_region"] = "WRONG"
        t.to_csv(out, index=False, sep=";")
        self.assertTrue(any("WRONG" in p for p in mmt.check(out)))

    def test_bad_region_name(self):
        p = os.path.join(self.d, "OTHER_TMA3_x" + mmt.OFFSETS_SUFFIX)
        pd.DataFrame([dict(region="WRONG_reg001", x=0, y=0, w=1, h=1)]).to_csv(p, index=False)
        with self.assertRaises(ValueError):
            mmt.template([p])


if __name__ == "__main__":
    unittest.main()
