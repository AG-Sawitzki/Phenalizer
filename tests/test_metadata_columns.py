"""Tests for the metadata section of settings.yaml (data dictionary), phenalizer.metadata.validate, seg_model /
seg_model_used, and what 01 / the worksheet merge / 03.1 / 03.2 do with them.

Synthetic settings, offsets, masters and AnnData only.

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_metadata_columns.py
"""
import contextlib
import datetime
import io
import json
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

import anndata as ad
import numpy as np
import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
_BOOT = tempfile.TemporaryDirectory()                      # phenalizer.settings loads a settings.yaml on import
with open(os.path.join(_BOOT.name, "settings.yaml"), "w") as _f:
    _f.write("project: {}\n")
os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(_BOOT.name, "settings.yaml"))
with contextlib.redirect_stdout(io.StringIO()):
    from phenalizer.settings import Settings, SettingsError  # noqa: E402

from phenalizer import metadata_sheet as ms  # noqa: E402
from phenalizer.metadata import (MetadataError, check_metadata_03, map_metadata, nearest, preview_remap,  # noqa: E402
                                 read_metadata, remap_metadata, resegment_list, seg_models, segmentation_used,
                                 validate, validation_problems)

SLIDE5 = "20260803_101X_ABC_HMB_bleach45minx2_TMA5_Scan1.er"
NOW = datetime.datetime(2026, 12, 1, 14, 30)
LATER = datetime.datetime(2026, 12, 2, 9, 0)

SECTION = textwrap.dedent("""\
    segmentation:
      active: mesmer_v1
      versions:
        mesmer_v1: {note: round 1}
    metadata:
      tissue_type:
        description: tissue of the punch
        read_by: [04 clustering.subset]
        required_before: clustering
        allowed: [duodenum, tonsil, stomach]
        example: duodenum
      seg_model:
        description: segmenter ID
        required_before: segmentation_round2
        example: mesmer_v1
      region_type:
        required_before: clustering
        allowed: [data, control, excluded]
      sample:
        description: patient sample
        free_text: true
    """)


def offsets(folder, stem, region_ids):
    rows = [dict(region=f"{stem}_reg{r:03d}", region_id=r, x=100 * r, y=50, w=10, h=20, n_px=1, n_parts=1,
                 largest_part=1.0, flags="") for r in region_ids]
    path = os.path.join(folder, stem + ms.OFFSETS_SUFFIX)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def adata_for(regions, n=2):
    obs = pd.DataFrame({"unique_region": [r for r in regions for _ in range(n)]})
    obs.index = [f"c{i}" for i in range(len(obs))]
    return ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs)


def quiet(fn, *a, **k):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        r = fn(*a, **k)
    return r, out.getvalue()


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        self.crops = os.path.join(self.root, "01_tissue_extract")
        os.makedirs(self.crops)
        self.off5 = offsets(self.crops, SLIDE5, [1, 2, 3])
        self.master = os.path.join(self.root, ms.MASTER_NAME)
        self.regions = [f"{SLIDE5}_reg00{i}" for i in (1, 2, 3)]
        self.settings = self.make_settings()

    def tearDown(self):
        self.tmp.cleanup()

    def make_settings(self, extra="", section=SECTION, name="settings.yaml"):
        path = os.path.join(self.root, name)
        with open(path, "w") as f:
            f.write(section + extra)
        return Settings(path)

    def table(self, **cols):
        df = pd.DataFrame({"qptiff_file": [SLIDE5] * 3, "region": ["1", "2", "3"]})
        for c, v in cols.items():
            df[c] = v
        return df


class SettingsSectionTest(Base):
    def test_section_resolved(self):
        spec = self.settings.metadata_spec()
        self.assertEqual(list(spec), ["tissue_type", "seg_model", "region_type", "sample"])
        self.assertEqual(spec["seg_model"]["allowed"], ("mesmer_v1",))          # the segmentation versions
        self.assertEqual(spec["seg_model"]["new_rows"], "mesmer_v1")            # = segmentation.active
        self.assertIsNone(spec["sample"]["allowed"])
        self.assertEqual(spec["tissue_type"]["read_by"], ["04 clustering.subset"])

    def test_model_folders_are_ids(self):
        models = os.path.join(self.root, "models")
        for d in ("Mesmer_model", "seg_epith_v001", "_old", ".tmp"):
            os.makedirs(os.path.join(models, d))
        s = self.make_settings(name="m.yaml")
        self.assertEqual(s.seg_model_ids(), ["mesmer_v1", "seg_epith_v001"])     # not the Mesmer weights
        self.assertEqual(s.metadata_spec()["seg_model"]["allowed"], ("mesmer_v1", "seg_epith_v001"))
        self.assertEqual(s.seg_model_source("mesmer_v1"), ("version", "mesmer_v1"))
        self.assertEqual(s.seg_model_source("seg_epith_v001")[1].name, "seg_epith_v001")
        with self.assertRaises(SettingsError):
            s.seg_model_source("Mesmer_model")
        validate(self.table(seg_model=["mesmer_v1", "seg_epith_v001", "mesmer_v1"]), s)
        with self.assertRaises(MetadataError) as e:
            validate(self.table(seg_model=["mesmer_v1", "seg_epith_v01", "mesmer_v1"]), s)
        self.assertIn("did you mean 'seg_epith_v001'?", str(e.exception))
        os.makedirs(os.path.join(models, "mesmer_v1"))                          # a folder with a version's name
        with self.assertRaises(SettingsError):
            self.make_settings(name="m2.yaml")

    def test_no_section_no_checks(self):
        s = self.make_settings(section="project: {}\n", name="plain.yaml")
        self.assertEqual(s.metadata_spec(), {})
        self.assertEqual(validation_problems(self.table(tissue_type=["x", "", "y"]), s, stage="clustering"), [])

    def test_bad_sections_stop(self):
        bad = {
            "unknown key": SECTION.replace("    example: duodenum", "    exampel: duodenum"),
            "seg_model with allowed": SECTION.replace("    example: mesmer_v1", "    allowed: [a]"),
            "neither allowed nor free": SECTION.replace("    allowed: [data, control, excluded]\n", ""),
            "bad stage": SECTION.replace("required_before: clustering", "required_before: annotation", 1),
            "example not allowed": SECTION.replace("example: duodenum", "example: colon"),
            "default as seg_model": SECTION.replace("    example: mesmer_v1", "    new_rows: default"),
            "no versions": SECTION.replace("  versions:\n    mesmer_v1: {note: round 1}\n", "")
                                  .replace("  active: mesmer_v1\n", ""),
        }
        for what, text in bad.items():
            with self.subTest(what), self.assertRaises(SettingsError):
                self.make_settings(section=text, name="bad.yaml")

    def test_subset_values_must_be_allowed(self):
        with self.assertRaises(SettingsError) as e:
            self.make_settings("clustering:\n  subset: {tissue_type: [Duodenum]}\n", name="sub.yaml")
        self.assertIn("Duodenum", str(e.exception))
        self.make_settings("clustering:\n  subset: {tissue_type: [duodenum]}\n  exclude: {region_type: [excluded]}\n",
                           name="sub2.yaml")


class ValidateTest(Base):
    def test_typo_stops_with_suggestion(self):
        df = self.table(tissue_type=["Duodenum", "tonsill", " stomach"], seg_model=["mesmer_v1"] * 3)
        with self.assertRaises(MetadataError) as e:
            validate(df, self.settings)
        msg = str(e.exception)
        self.assertIn(f"{SLIDE5}_reg001: tissue_type = 'Duodenum' is not allowed -> did you mean 'duodenum'?", msg)
        self.assertIn("'tonsill' is not allowed -> did you mean 'tonsil'?", msg)
        self.assertIn("' stomach' is not allowed -> did you mean 'stomach'?", msg)      # spaces count
        self.assertEqual(nearest("CONTROL ", ("data", "control", "excluded")), "control")

    def test_free_text_and_excluded_pass(self):
        df = self.table(tissue_type=["duodenum", "", "tonsil"], seg_model=["mesmer_v1"] * 3,
                        region_type=["data", "excluded", "control"], sample=["P 01 / a", "anything", ""],
                        donor_age=["54", "x", ""])                        # a column the section does not know
        self.assertIs(validate(df, self.settings), df)

    def test_seg_model_empty_or_unknown_stops(self):
        with self.assertRaises(MetadataError) as e:
            validate(self.table(seg_model=["mesmer_v1", "", "mesmer_v2"]), self.settings)
        msg = str(e.exception)
        self.assertIn(f"{SLIDE5}_reg002: seg_model is empty", msg)
        self.assertIn("'mesmer_v2' is not allowed -> did you mean 'mesmer_v1'?", msg)
        with self.assertRaises(MetadataError) as e:
            validate(self.table(), self.settings)
        self.assertIn("column seg_model is missing", str(e.exception))

    def test_required_before_stage(self):
        df = self.table(seg_model=["mesmer_v1"] * 3, tissue_type=["duodenum", "", ""])
        validate(df, self.settings, stage="preprocessing")                # tissue_type needed only before clustering
        with self.assertRaises(MetadataError) as e:
            validate(df, self.settings, stage="clustering")
        self.assertIn("tissue_type is empty in 2 region(s) but needed before clustering", str(e.exception))

    def test_partial_upload_checks_values_only(self):
        validate(self.table(tissue_type=["duodenum", "", ""]), self.settings, partial=True)   # no seg_model: fine
        with self.assertRaises(MetadataError):
            validate(self.table(tissue_type=["colon", "", ""]), self.settings, partial=True)

    def test_all_empty_subset_column_stops_03_1(self):
        s = self.make_settings("clustering:\n  subset: {region_type: [data]}\n", name="sub.yaml")
        ms.update_master(self.root, [self.off5], now=NOW, settings=s)
        meta = read_metadata(self.master)
        self.assertIn("region_type", meta.columns)                        # managed: kept although empty
        a = adata_for(self.regions)
        map_metadata(a, meta, verbose=False)
        with self.assertRaises(MetadataError) as e:
            quiet(check_metadata_03, a, meta, s)
        self.assertIn("column region_type is used by clustering.subset but empty in 3 region(s)", str(e.exception))


class MasterWithSettingsTest(Base):
    def test_01_fills_seg_model_and_writes_dictionary(self):
        r = ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        self.assertEqual(list(m.columns), ["qptiff_file", "region", "unique_region", "tissue_type", "seg_model",
                                           "region_type", "sample"])
        self.assertEqual(m.seg_model.tolist(), ["mesmer_v1"] * 3)
        self.assertEqual(m.tissue_type.tolist(), [""] * 3)
        with open(r["dictionary"]) as f:
            d = f.read()
        self.assertEqual(os.path.basename(r["dictionary"]), "metadata_columns.txt")
        self.assertIn("allowed:       duodenum | tonsil | stomach", d)
        self.assertIn("written by 01: mesmer_v1", d)
        self.assertIn("allowed:       free text", d)
        offsets(self.crops, SLIDE5, [1, 2, 3, 4])                         # a later run: one region more
        r = ms.update_master(self.root, [self.off5], now=LATER, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        self.assertEqual(m.seg_model.tolist(), ["mesmer_v1"] * 4)
        self.assertIn("1 regions and 0 columns added, 1 cells filled", r["note"])

    def test_filled_seg_model_never_changed(self):
        ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        m.loc[1, "seg_model"] = "seg_epith_v001"                          # a trained model, set by hand
        m.to_csv(self.master, index=False)
        r = ms.update_master(self.root, [self.off5], now=LATER, settings=self.settings)
        self.assertFalse(r["master_written"])
        self.assertEqual(ms.read_sheet(self.master)[0].loc[1, "seg_model"], "seg_epith_v001")
        self.assertTrue(any("seg_epith_v001" in w for w in r["warnings"]))  # not in settings: warned, kept

    def test_old_master_with_seg_category(self):
        ms.update_master(self.root, [self.off5], now=NOW)                 # without settings (as on 2026-12-01)
        m = ms.read_sheet(self.master)[0].rename(columns={"seg_model": "seg_category"})
        m.to_csv(self.master, index=False)
        r = ms.update_master(self.root, [self.off5], now=LATER, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        self.assertNotIn("seg_category", m.columns)
        self.assertEqual(list(m.columns)[3:6], ["tissue_type", "seg_model", "region_type"])   # in its place
        self.assertEqual(m.seg_model.tolist(), ["mesmer_v1"] * 3)
        self.assertTrue(r["backup"])
        rep = pd.read_csv(r["report"], dtype=str, keep_default_na=False)
        self.assertEqual(rep[rep.action == "removed_column"].column.tolist(), ["seg_category"])
        m = m.rename(columns={"seg_model": "seg_category"})               # one with values: stops
        m.to_csv(self.master, index=False)
        with self.assertRaises(ms.SheetError):
            ms.update_master(self.root, [self.off5], now=LATER, settings=self.settings)

    def test_hand_made_master_untouched(self):
        pd.DataFrame({"qptiff_file": [SLIDE5], "region": [1], "sample": ["P1"]}).to_csv(self.master, index=False)
        with open(self.master) as f:
            before = f.read()
        r = ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        self.assertFalse(r["master_written"])
        with open(self.master) as f:
            self.assertEqual(f.read(), before)
        self.assertEqual(len(r["missing"]), 2)

    def test_excel_semicolon_bom_checked(self):
        ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        m.loc[0, "tissue_type"] = "duodenum"
        m.loc[1, "tissue_type"] = "Tonsil"
        sheet = os.path.join(self.root, "TMA5_metadata.csv")
        m.to_csv(sheet, index=False, sep=";", encoding="utf-8-sig")
        problems = ms.check(sheet, self.settings)
        self.assertEqual(len(problems), 1)
        self.assertIn("'Tonsil' is not allowed -> did you mean 'tonsil'?", problems[0])


class UploadTest(Base):
    def setUp(self):
        super().setUp()
        ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)

    def test_upload_typo_not_merged(self):
        ws, _ = ms.worksheet(SLIDE5, self.off5, self.master)
        ws.loc[0, "tissue_type"] = "duodenun"
        up = os.path.join(self.root, "TMA5_metadata.csv")
        ws.to_csv(up, index=False)
        with open(self.master) as f:
            before = f.read()
        with self.assertRaises(ms.SheetError) as e:
            ms.merge_upload(self.master, up, SLIDE5, "TMA5", self.off5, now=LATER, settings=self.settings)
        self.assertIn("did you mean 'duodenum'?", str(e.exception))
        with open(self.master) as f:
            self.assertEqual(f.read(), before)

    def test_old_worksheet_with_empty_seg_category_merges(self):
        up = os.path.join(self.root, "TMA5_metadata.csv")
        pd.DataFrame({"qptiff_file": [SLIDE5] * 2, "region": ["1", "2"], "unique_region": self.regions[:2],
                      "tissue_type": ["tonsil", ""], "seg_category": ["", ""], "region_type": ["data", ""]}
                     ).to_csv(up, index=False)
        r = ms.merge_upload(self.master, up, SLIDE5, "TMA5", self.off5, now=LATER, settings=self.settings)
        self.assertEqual((r["filled"], r["added_columns"], r["conflicts"]), (2, 0, 0))
        m = ms.read_sheet(self.master)[0]
        self.assertNotIn("seg_category", m.columns)
        self.assertEqual(m.seg_model.tolist(), ["mesmer_v1"] * 3)


class SegModelTest(Base):
    def setUp(self):
        super().setUp()
        ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        self.seg = os.path.join(self.root, "02_segmentation")
        os.makedirs(os.path.join(self.seg, "_runner"))

    def test_model_selection(self):
        by = seg_models(self.master, self.settings, self.regions)
        self.assertEqual(by, {r: "mesmer_v1" for r in self.regions})
        with self.assertRaises(MetadataError):
            seg_models(self.master, self.settings, self.regions + [f"{SLIDE5}_reg009"])
        m = ms.read_sheet(self.master)[0]
        m.loc[2, "seg_model"] = ""
        m.to_csv(self.master, index=False)
        with self.assertRaises(MetadataError) as e:
            seg_models(self.master, self.settings)
        self.assertIn(f"{SLIDE5}_reg003: seg_model is empty", str(e.exception))

    def test_segmentation_used_from_records(self):
        self.assertEqual(set(segmentation_used(self.seg, self.regions).values()), {""})      # no record: unknown
        with open(os.path.join(self.seg, "segmentation_mesmer_v1.yaml"), "w") as f:
            yaml.safe_dump({"segmentation_version": "mesmer_v1"}, f)
        with open(os.path.join(self.seg, "_runner", f"{self.regions[2]}.done.json"), "w") as f:
            json.dump({"segmentation_version": "seg_epith_v001"}, f)
        used = segmentation_used(self.seg, self.regions)
        self.assertEqual(list(used.values()), ["mesmer_v1", "mesmer_v1", "seg_epith_v001"])
        with open(os.path.join(self.seg, "segmentation_v0.yaml"), "w") as f:
            yaml.safe_dump({"segmentation_version": "v0"}, f)
        self.assertEqual(segmentation_used(self.seg, self.regions)[self.regions[0]], "")    # two versions

    def test_03_1_writes_seg_model_used_and_lists_mismatch(self):
        with open(os.path.join(self.seg, "segmentation_mesmer_v1.yaml"), "w") as f:
            yaml.safe_dump({"segmentation_version": "mesmer_v1"}, f)
        two = SECTION.replace("    mesmer_v1: {note: round 1}", "    mesmer_v1: {note: round 1}\n"
                              "    mesmer_v2: {note: two}")
        s = self.make_settings(section=two, name="two.yaml")
        m = ms.read_sheet(self.master)[0]
        m.loc[1, "seg_model"] = "mesmer_v2"
        m.to_csv(self.master, index=False)
        meta = read_metadata(self.master)
        a = adata_for(self.regions)
        map_metadata(a, meta, verbose=False)
        todo, out = quiet(check_metadata_03, a, meta, s, self.seg)
        self.assertEqual(a.obs["seg_model_used"].unique().tolist(), ["mesmer_v1"])
        self.assertEqual(todo, [(self.regions[1], "mesmer_v2", "mesmer_v1")])
        self.assertIn("re-segment these", out)
        self.assertEqual(quiet(resegment_list, a)[0], todo)
        # 03.2: the dry run says so when seg_model changes back, and the re-mapping lists what is left
        m.loc[1, "seg_model"] = "mesmer_v1"
        m.loc[2, "seg_model"] = "mesmer_v2"
        m.to_csv(self.master, index=False)
        (diff, stop), out = quiet(preview_remap, a, self.master, s)
        self.assertEqual(stop, [])
        self.assertIn("seg_model changes in 2 region(s)", out)
        self.assertIn(f"{self.regions[2]}: seg_model mesmer_v2, segmented with mesmer_v1", out)
        _, out = quiet(remap_metadata, a, self.master, s)
        self.assertIn("1 region(s) were segmented with another model", out)

    def test_03_2_stops_on_typo(self):
        meta = read_metadata(self.master)
        a = adata_for(self.regions)
        map_metadata(a, meta, verbose=False)
        m = ms.read_sheet(self.master)[0]
        m.loc[0, "region_type"] = "Excluded"
        m.to_csv(self.master, index=False)
        (diff, stop), _ = quiet(preview_remap, a, self.master, self.settings)
        self.assertTrue(any("did you mean 'excluded'?" in x for x in stop))
        with self.assertRaises(MetadataError):
            quiet(remap_metadata, a, self.master, self.settings)

    def test_no_section_03_1_unchanged(self):
        s = self.make_settings(section="project: {}\n", name="plain.yaml")
        meta = read_metadata(self.master)
        a = adata_for(self.regions)
        map_metadata(a, meta, verbose=False)
        self.assertIsNone(check_metadata_03(a, meta, s, self.seg))
        self.assertNotIn("seg_model_used", a.obs.columns)


class ToolsTest(Base):
    def test_check_cli_and_readme(self):
        ms.update_master(self.root, [self.off5], now=NOW, settings=self.settings)
        m = ms.read_sheet(self.master)[0]
        m.loc[0, "region_type"] = "contol"
        m.to_csv(self.master, index=False)
        tool = os.path.join(HERE, "..", "tools", "make_metadata_template.py")
        p = subprocess.run([sys.executable, tool, "--check", self.master, "--settings", self.settings.path],
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 1, p.stdout + p.stderr)
        self.assertIn("did you mean 'control'?", p.stdout)
        env = {k: v for k, v in os.environ.items() if k != "PHENALIZER_SETTINGS"}
        p = subprocess.run([sys.executable, tool, "--check", self.master], capture_output=True, text=True, env=env)
        self.assertEqual(p.returncode, 1, p.stdout + p.stderr)          # without settings: the basic region_type check
        self.assertIn("(allowed: data, control, excluded or empty)", p.stdout)
        self.assertNotIn("did you mean", p.stdout)
        sys.path.insert(0, os.path.join(HERE, "..", "tools"))
        import prepare_annotation_trial as pat
        with open(os.path.join(self.root, ms.DICTIONARY_NAME)) as f:
            dictionary = f.read()
        st = dict(n=3, done=0, display=0, ome_bytes=0, other_bytes=0, missing=[])
        text = pat.readme("TMA5", SLIDE5, self.root, pd.DataFrame({"region": self.regions}), pd.DataFrame(), ["ok"],
                          st, "archive", "TopGut_PCF_analysis", "", 3, False, dictionary)
        self.assertIn("METADATA COLUMNS (TMA5_metadata.csv)", text)
        self.assertIn("duodenum | tonsil | stomach", text)
        self.assertIn("seg_model is filled in already", text)


if __name__ == "__main__":
    unittest.main()
