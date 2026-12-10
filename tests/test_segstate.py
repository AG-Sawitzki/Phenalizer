"""Tests for the per-region segmentation state (phenalizer/segstate.py), the runner's helpers
(tools/segment_regions.py) and the '__' rule: file names with the seg_model ID, the record, the up-to-date rule
per field, manifest vs computed checksum, temp -> rename -> delete the old set, two sets, failure without fallback,
legacy mode, 03.1's check. A fake segmenter writes the files (no SPACEc, no Mesmer).

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_segstate.py
"""
import contextlib
import hashlib
import importlib.util
import io
import json
import os
import tempfile
import textwrap
import time
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
_BOOT = tempfile.TemporaryDirectory()                      # phenalizer.settings loads a settings.yaml on import
with open(os.path.join(_BOOT.name, "settings.yaml"), "w") as _f:
    _f.write("project: {}\n")
os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(_BOOT.name, "settings.yaml"))
with contextlib.redirect_stdout(io.StringIO()):
    from phenalizer.settings import Settings, SettingsError  # noqa: E402
from phenalizer import segstate as ss  # noqa: E402
from phenalizer.metadata import MetadataError, segmentation_used, validation_problems  # noqa: E402

SLIDE = "20261106_TEST_TMA1_Scan1.er"
R1, R2 = f"{SLIDE}_reg001", f"{SLIDE}_reg002"
T1, T2 = R1 + ".tif", R2 + ".tif"

SEG = textwrap.dedent("""\
    segmentation:
      nuclei_channel: DAPI
      active: mesmer_v1
      versions:
        mesmer_v1:
          global_threshold: [0.90, 0.999]
          membrane: {E-cadherin: [90, 99.7, 1.0], CD45: [85, 99.5, 0.5]}
        mesmer_v2:
          global_threshold: [0.80, 0.999]
          membrane: {E-cadherin: [90, 99.7, 1.0]}
    """)
META = textwrap.dedent("""\
    metadata:
      seg_model:
        required_before: segmentation_round2
      region_type:
        allowed: [data, control, excluded]
    """)


def _runner():
    spec = importlib.util.spec_from_file_location("segment_regions", os.path.join(REPO, "tools", "segment_regions.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fake_segment(cells=3, fail=False, detail=True, empty_table=False, zero_mask=False):
    """segment_fn writing what the batch function writes (names with the suffix), into the given folders."""
    calls = []

    def fn(tif, sdir, pdir, suffix, recipe):
        calls.append((tif, suffix, recipe["fingerprint"]))
        if fail:
            raise RuntimeError("Mesmer exploded")
        stem = ss.region_key(tif) + suffix
        os.makedirs(os.path.join(sdir, ss.MASK_SUBDIR), exist_ok=True)
        if empty_table:                                                      # what SPACEc writes on no features
            open(os.path.join(sdir, f"{stem}_features.csv"), "w").close()
        else:
            pd.DataFrame({"label": range(1, cells + 1), "DAPI": [1.0] * cells}).to_csv(
                os.path.join(sdir, f"{stem}_features.csv"), index=False)
        masks = np.zeros((3, 4), np.int32) if zero_mask else np.arange(12, dtype=np.int32).reshape(3, 4)
        with open(os.path.join(pdir, f"masks_{stem}.npz"), "wb") as f:     # + the recipe, to check which made it
            np.savez_compressed(f, masks=masks, recipe=np.array(recipe["fingerprint"]))
        ss.save_overlay(os.path.join(pdir, f"overlay_{stem}.npz"), np.full((1, 3, 4, 3), 0.5, np.float32))
        kinds = ["mask_overview"] + (["mask_detail"] if detail else [])
        for k in kinds:
            with open(os.path.join(sdir, ss.MASK_SUBDIR, f"{stem}_{k}.png"), "wb") as f:
                f.write(b"png")
    fn.calls = calls
    return fn


class Project:
    """A synthetic project: settings.yaml, crops (tiny TIFFs), the slide's channel file, output folders."""

    def __init__(self, tmp, metadata=False, extra=""):
        import tifffile
        self.root = tmp
        self.crops = os.path.join(tmp, "01_tissue_extract")
        self.data = os.path.join(tmp, "data")
        self.seg = os.path.join(tmp, "02_segmentation")
        self.pickles = os.path.join(self.seg, "04_Mesmer_segmentation_results")
        for d in (self.crops, self.data, self.seg, self.pickles):
            os.makedirs(d, exist_ok=True)
        for i, t in enumerate((T1, T2)):
            tifffile.imwrite(os.path.join(self.crops, t), np.full((3, 8, 8), i + 1, np.uint16), photometric="minisblack")
        with open(os.path.join(self.data, SLIDE + "_channelnames.txt"), "w") as f:
            f.write("DAPI\nCD45\nE-cadherin\n")
        self.settings_path = os.path.join(tmp, "settings.yaml")
        self.write_settings(metadata, extra)
        if metadata:
            self.write_metadata({R1: "mesmer_v1", R2: "mesmer_v1"})

    def write_settings(self, metadata=False, extra="", seg=SEG):
        with open(self.settings_path, "w") as f:
            f.write(seg + (META if metadata else "") + extra)

    def write_metadata(self, models):
        pd.DataFrame({"qptiff_file": [SLIDE] * len(models), "region": [k[-3:] for k in models],
                      "unique_region": list(models), "seg_model": list(models.values()),
                      "region_type": ["data"] * len(models)}).to_csv(os.path.join(self.root, "metadata.csv"),
                                                                    index=False)

    def ctx(self):
        return ss.Context(Settings(self.settings_path), self.seg, self.pickles, self.crops, self.data, self.root)


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


class TestNames(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(ss.parse_name(f"{R1}__mesmer_v1_features.csv"), ("features", R1, "mesmer_v1"))
        self.assertEqual(ss.parse_name(f"seg_output_{R1}__mesmer_v1.pickle"), ("seg_output", R1, "mesmer_v1"))
        self.assertEqual(ss.parse_name(f"overlay_{R1}.pickle"), ("overlay_pickle", R1, None))
        self.assertEqual(ss.parse_name(f"masks_{R1}__v1.npz"), ("masks", R1, "v1"))
        self.assertEqual(ss.parse_name(f"overlay_{R1}__v1.npz"), ("overlay", R1, "v1"))
        self.assertEqual(ss.parse_name(f"{R1}__v2_mask_overview.png"), ("mask_overview", R1, "v2"))
        self.assertIsNone(ss.parse_name("check_features.csv"))
        self.assertEqual(ss.region_key(f"{R1}__mesmer_v1_features.csv"), R1)
        self.assertEqual(ss.region_key(T1), R1)

    def test_double_underscore_refused(self):
        for bad in ("a__b", "", "a/b"):
            with self.assertRaises(ss.SegStateError):
                ss.check_id(bad)
        self.assertEqual(ss.check_id("mesmer_v1"), "mesmer_v1")

    def test_region_re_new_names(self):
        from phenalizer import channels
        self.assertEqual(channels.region_slide(f"{R1}__mesmer_v1_features.csv"), SLIDE)
        self.assertEqual(channels.region_slide(f"{R1}_features.csv"), SLIDE)


class TestSettingsRules(unittest.TestCase):
    def test_version_name_with_double_underscore(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "settings.yaml")
            with open(p, "w") as f:
                f.write("segmentation:\n  active: a__b\n  versions:\n    a__b: {global_threshold: [0, 1], "
                        "membrane: {X: [1, 99, 1]}}\n")
            with self.assertRaisesRegex(SettingsError, "__"):
                Settings(p)

    def test_model_folder_with_double_underscore(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.makedirs(os.path.join(tmp, "models", "seg__x"))
            p = os.path.join(tmp, "settings.yaml")
            with open(p, "w") as f:
                f.write(SEG)
            with self.assertRaisesRegex(SettingsError, "__"):
                Settings(p).seg_model_ids()

    def test_metadata_value_with_double_underscore(self):
        with tempfile.TemporaryDirectory() as tmp:
            pr = Project(tmp, metadata=True)
            df = pd.DataFrame({"qptiff_file": [SLIDE], "region": ["001"], "unique_region": [R1],
                               "seg_model": ["mesmer__v1"], "region_type": ["data"]})
            probs = validation_problems(df, Settings(pr.settings_path))
            self.assertTrue(any("contains '__'" in p for p in probs), probs)

    def test_slurm_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            pr = Project(tmp)
            self.assertIsNone(Settings(pr.settings_path)["segmentation"]["slurm"])     # absent = None
            pr.write_settings(seg=SEG.replace("  active:", "  slurm: {partition: cpu, threads: 16}\n  active:"))
            self.assertEqual(Settings(pr.settings_path)["segmentation"]["slurm"], {"partition": "cpu", "threads": 16})
            for bad in ("{threads: 0}", "{gpu: 1}", "{partition: 'a b'}"):
                pr.write_settings(seg=SEG.replace("  active:", f"  slurm: {bad}\n  active:"))
                with self.assertRaises(SettingsError):
                    Settings(pr.settings_path)


class TestUpToDate(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.p = Project(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def run_one(self, tif=T1, model="mesmer_v1", fn=None, ctx=None):
        return ss.run_region(ctx or self.p.ctx(), tif, model, fn or fake_segment(), runner="test")

    def state(self, tif=T1, model="mesmer_v1", ctx=None):
        return ss.region_status((ctx or self.p.ctx()).refresh(), tif, model)

    def test_todo_then_up_to_date_and_record(self):
        self.assertEqual(self.state().state, ss.TODO)
        res, before = self.run_one()
        self.assertEqual((res, before.state), ("done", ss.TODO))
        st = self.state()
        self.assertEqual(st.state, ss.UP_TO_DATE, st.reasons)
        rec = ss.read_record(self.p.seg, R1)
        self.assertEqual(rec["record_version"], 2)
        self.assertEqual(rec["seg_model"], "mesmer_v1")
        self.assertEqual(rec["membrane_recipe"], Settings(self.p.settings_path).membrane_recipe("mesmer_v1")["fingerprint"])
        with open(os.path.join(self.p.crops, T1), "rb") as f:
            self.assertEqual(rec["crop"]["checksum"], hashlib.sha256(f.read()).hexdigest())
        self.assertEqual(rec["crop"]["checksum_source"], "computed")
        self.assertEqual(rec["crop"]["shape"], [3, 8, 8])
        self.assertIsNone(rec["crop"]["offset"])
        for k in ("host", "cpu_model", "threads", "packages"):
            self.assertIn(k, rec)
        self.assertIn("numpy", rec["packages"])
        for k in ss.REQUIRED + ss.OPTIONAL:
            self.assertTrue(os.path.exists(ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v1")[k]), k)
        self.assertEqual(os.listdir(os.path.join(self.p.seg, ss.RUNNER_DIR, ss.STAGING_DIR)), [])
        res, _ = self.run_one()                                       # second time: skipped
        self.assertEqual(res, "skipped")
        self.assertEqual(segmentation_used(self.p.seg, [R1]), {R1: "mesmer_v1"})

    def test_rule_seg_model(self):
        self.run_one()
        st = self.state(model="mesmer_v2")
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("seg_model" in r for r in st.reasons))

    def test_rule_recipe(self):
        self.run_one()
        self.p.write_settings(seg=SEG.replace("[0.90, 0.999]", "[0.91, 0.999]"))
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any(r.startswith("recipe") for r in st.reasons), st.reasons)

    def test_rule_params(self):
        self.run_one()
        self.p.write_settings(seg=SEG.replace("nuclei_channel: DAPI", "nuclei_channel: DAPI\n  diameter: 12"))
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("diameter" in r for r in st.reasons), st.reasons)

    def test_rule_channel_file(self):
        self.run_one()
        with open(os.path.join(self.p.data, SLIDE + "_channelnames.txt"), "w") as f:
            f.write("DAPI\nE-cadherin\nCD45\n")
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("channel file" in r for r in st.reasons))

    def test_rule_crop_content_same_size(self):
        import tifffile
        self.run_one()
        time.sleep(0.01)
        tifffile.imwrite(os.path.join(self.p.crops, T1), np.full((3, 8, 8), 7, np.uint16), photometric="minisblack")
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("sha256" in r for r in st.reasons), st.reasons)

    def test_crop_touched_same_content_stays_up_to_date(self):
        self.run_one()
        p = os.path.join(self.p.crops, T1)
        os.utime(p, ns=(time.time_ns(), time.time_ns() + 10 ** 9))
        self.assertEqual(self.state().state, ss.UP_TO_DATE)          # re-hashed, same sha256

    def test_rule_crop_size_and_offset(self):
        import tifffile
        self.run_one()
        pd.DataFrame({"region": [R1, R2], "region_id": [1, 2], "x": [10, 50], "y": [0, 0], "w": [8, 8],
                      "h": [8, 8], "flags": ["", ""]}).to_csv(
            os.path.join(self.p.crops, SLIDE + "_region_offsets.csv"), index=False)
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("offset" in r for r in st.reasons), st.reasons)
        self.run_one()
        self.assertEqual(self.state().state, ss.UP_TO_DATE)
        self.assertEqual(ss.read_record(self.p.seg, R1)["crop"]["offset"], {"x": 10, "y": 0, "w": 8, "h": 8})
        tifffile.imwrite(os.path.join(self.p.crops, T1), np.full((3, 9, 8), 1, np.uint16), photometric="minisblack")
        st = self.state()
        self.assertTrue(any("crop bytes" in r for r in st.reasons) and any("crop shape" in r for r in st.reasons),
                        st.reasons)

    def test_manifest_checksum(self):
        with open(os.path.join(self.p.crops, T1), "rb") as f:
            size = len(f.read())
        pd.DataFrame({"file": [T1], "bytes": [size], "sha256": ["ab" * 32]}).to_csv(
            os.path.join(self.p.crops, SLIDE + "_handover.csv"), index=False)
        self.run_one()
        rec = ss.read_record(self.p.seg, R1)
        self.assertEqual((rec["crop"]["checksum"], rec["crop"]["checksum_source"]), ("ab" * 32, "manifest"))
        self.assertEqual(self.state().state, ss.UP_TO_DATE)
        pd.DataFrame({"file": [T1], "bytes": [size], "sha256": ["cd" * 32]}).to_csv(
            os.path.join(self.p.crops, SLIDE + "_handover.csv"), index=False)
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        pd.DataFrame({"file": [T1], "bytes": [size + 1], "sha256": ["ab" * 32]}).to_csv(
            os.path.join(self.p.crops, SLIDE + "_handover.csv"), index=False)
        st = self.state()
        self.assertEqual(st.state, ss.OUT_OF_DATE)
        self.assertTrue(any("manifest" in r for r in st.reasons), st.reasons)
        with self.assertRaisesRegex(ss.SegStateError, "manifest"):
            self.run_one()

    def test_new_model_replaces_old_set(self):
        self.run_one(T1)
        self.run_one(T2)
        old = ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v1")
        res, before = self.run_one(T1, "mesmer_v2")
        self.assertEqual((res, before.state), ("done", ss.OUT_OF_DATE))
        self.assertFalse(any(os.path.exists(p) for p in old.values()))
        new = ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v2")
        self.assertTrue(all(os.path.exists(new[k]) for k in ss.REQUIRED))
        self.assertEqual(self.state(T1, "mesmer_v2").state, ss.UP_TO_DATE)
        self.assertEqual(self.state(T2, "mesmer_v1").state, ss.UP_TO_DATE)    # the other region untouched
        with np.load(new["masks"]) as z:                                       # made with v2's recipe
            self.assertEqual(str(z["recipe"]), Settings(self.p.settings_path).membrane_recipe("mesmer_v2")["fingerprint"])

    def test_stale_optional_file_removed(self):
        self.run_one()
        self.p.write_settings(seg=SEG.replace("[0.90, 0.999]", "[0.91, 0.999]"))
        self.run_one(fn=fake_segment(detail=False))
        self.assertFalse(os.path.exists(ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v1")["mask_detail"]))

    def test_two_complete_sets_stop(self):
        self.run_one()
        fn = fake_segment()
        sdir, pdir = os.path.join(self.p.root, "x"), os.path.join(self.p.root, "x", "p")
        os.makedirs(pdir)
        fn(T1, sdir, pdir, "__mesmer_v2", Settings(self.p.settings_path).membrane_recipe("mesmer_v2"))
        for k, p in ss.set_files(sdir, pdir, R1, "mesmer_v2").items():
            if os.path.exists(p):
                os.replace(p, ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v2")[k])
        st = self.state()
        self.assertEqual(st.state, ss.DOUBLED)
        with self.assertRaisesRegex(ss.SegStateError, "doubled"):
            self.run_one(model="mesmer_v2")

    def test_failure_never_falls_back(self):
        self.run_one()
        self.p.write_settings(seg=SEG.replace("[0.90, 0.999]", "[0.91, 0.999]"))
        with self.assertRaisesRegex(RuntimeError, "exploded"):
            self.run_one(fn=fake_segment(fail=True))
        st = self.state()
        self.assertEqual(st.state, ss.FAILED)
        self.assertTrue(os.path.exists(ss.set_files(self.p.seg, self.p.pickles, R1, "mesmer_v1")["features"]))
        self.assertEqual(os.listdir(os.path.join(self.p.seg, ss.RUNNER_DIR, ss.STAGING_DIR)), [])
        self.run_one(T2)
        with self.assertRaisesRegex(ss.SegStateError, "failed"):
            quiet(ss.files_for_03, self.p.ctx())
        self.run_one()
        self.assertEqual(self.state().state, ss.UP_TO_DATE)
        self.assertFalse(os.path.exists(ss.failed_path(self.p.seg, R1)))

    def test_missing_output_is_a_failure(self):
        def no_overlay(tif, sdir, pdir, suffix, recipe):
            fake_segment()(tif, sdir, pdir, suffix, recipe)
            os.remove(os.path.join(pdir, f"overlay_{ss.region_key(tif)}{suffix}.npz"))
        with self.assertRaisesRegex(ss.SegStateError, "overlay"):
            self.run_one(fn=no_overlay)
        self.assertEqual(self.state().state, ss.FAILED)
        self.assertFalse(os.path.exists(ss.record_path(self.p.seg, R1)))

    def test_files_without_record_are_partial(self):
        self.run_one()
        os.remove(ss.record_path(self.p.seg, R1))
        self.assertEqual(self.state().state, ss.PARTIAL)
        self.run_one()
        self.assertEqual(self.state().state, ss.UP_TO_DATE)

    def test_trained_model_not_supported(self):
        os.makedirs(os.path.join(self.p.root, "models", "seg_epith_v001"))
        with self.assertRaisesRegex(ss.SegStateError, "not supported yet"):
            self.run_one(model="seg_epith_v001")

    def test_files_for_03(self):
        with self.assertRaisesRegex(ss.SegStateError, "todo 2"):
            quiet(ss.files_for_03, self.p.ctx())
        self.run_one(T1)
        self.run_one(T2)
        out = quiet(ss.files_for_03, self.p.ctx())
        self.assertEqual(sorted(out), [R1, R2])
        self.assertEqual(out[R1]["seg_model_used"], "mesmer_v1")
        self.assertTrue(out[R1]["features"].endswith(f"{R1}__mesmer_v1_features.csv"))


class TestMetadataModels(unittest.TestCase):
    """The two-version case: seg_model per region from metadata.csv; one region changed -> only it out of date."""

    def test_per_region_models(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp, metadata=True)
            p.write_metadata({R1: "mesmer_v1", R2: "mesmer_v2"})
            ctx = p.ctx()
            ctx.mesmer_model_dir = os.path.join(tmp, "models")          # checked before any region is segmented
            os.makedirs(os.path.join(ctx.mesmer_model_dir, "Mesmer_model", "MultiplexSegmentation"))
            self.assertEqual(ss.seg_models_for(ctx, [R1, R2]), {R1: "mesmer_v1", R2: "mesmer_v2"})
            from phenalizer import segmentation
            fn = fake_segment()
            orig = segmentation._segment_fn
            segmentation._segment_fn = lambda ctx, previews, model_path="./models": fn
            try:
                res = quiet(segmentation.segment_regions, ctx, [T1, T2], runner="test")
                self.assertEqual(res, {R1: "done", R2: "done"})
                fps = {m: ctx.recipe_for(m)["fingerprint"] for m in ("mesmer_v1", "mesmer_v2")}
                self.assertEqual([c[1:] for c in fn.calls], [("__mesmer_v1", fps["mesmer_v1"]),
                                                             ("__mesmer_v2", fps["mesmer_v2"])])
                for v in ("mesmer_v1", "mesmer_v2"):
                    self.assertTrue(os.path.exists(os.path.join(p.seg, f"segmentation_{v}.yaml")))
                p.write_metadata({R1: "mesmer_v2", R2: "mesmer_v2"})
                by = ss.seg_models_for(ctx, [R1, R2])
                sts = ss.statuses(ctx, [T1, T2], by)
                self.assertEqual([s.state for s in sts], [ss.OUT_OF_DATE, ss.UP_TO_DATE])
                with self.assertRaisesRegex(ss.SegStateError, R1):
                    quiet(ss.files_for_03, ctx)
                res = quiet(segmentation.segment_regions, ctx, [T1, T2], runner="test")
                self.assertEqual(res, {R1: "done", R2: "skipped"})
                self.assertFalse(os.path.exists(ss.set_files(p.seg, p.pickles, R1, "mesmer_v1")["features"]))
                out = quiet(ss.files_for_03, ctx)
                self.assertEqual({k: v["seg_model_used"] for k, v in out.items()}, {R1: "mesmer_v2", R2: "mesmer_v2"})
            finally:
                segmentation._segment_fn = orig

    def test_bad_metadata_value_stops_with_nearest(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp, metadata=True)
            p.write_metadata({R1: "Mesmer_v1", R2: "mesmer_v1"})
            with self.assertRaisesRegex(MetadataError, "mesmer_v1"):
                ss.seg_models_for(p.ctx(), [R1, R2])


class TestLegacy(unittest.TestCase):
    def make_legacy(self, p):
        for key in (R1, R2):
            files = ss.legacy_files(p.seg, p.pickles, key)
            os.makedirs(os.path.dirname(files["mask_overview"]), exist_ok=True)
            for k in ("features", "seg_output", "overlay_pickle", "mask_overview"):     # the old format
                with open(files[k], "w") as f:
                    f.write("label,DAPI\n1,1\n")

    def test_legacy_reads_with_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            self.make_legacy(p)
            warned = []
            out = ss.files_for_03(p.ctx(), warn=warned.append)
            self.assertEqual(sorted(out), [R1, R2])
            self.assertTrue(warned and "legacy mode" in warned[0] and os.path.basename(tmp) in warned[0])
            self.assertTrue(out[R1]["features"].endswith(f"{R1}_features.csv"))
            self.assertTrue(out[R1]["overlay"].endswith(f"overlay_{R1}.pickle"))
            with self.assertRaisesRegex(ss.SegStateError, "old-style"):
                ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(), runner="test")

    def test_legacy_with_metadata_section_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp, metadata=True)
            self.make_legacy(p)
            with self.assertRaisesRegex(ss.SegStateError, "metadata section"):
                ss.files_for_03(p.ctx(), warn=lambda m: None)

    def test_mixed_folder_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            self.make_legacy(p)
            new = ss.set_files(p.seg, p.pickles, R2, "mesmer_v1")
            with open(new["features"], "w") as f:
                f.write("x")
            with self.assertRaisesRegex(ss.SegStateError, "mixed"):
                ss.files_for_03(p.ctx(), warn=lambda m: None)

    def test_find_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            self.make_legacy(p)
            m, files = ss.find_set(p.seg, p.pickles, R1)
            self.assertIsNone(m)
            self.assertTrue(files["features"].endswith(f"{R1}_features.csv"))


class TestReaders(unittest.TestCase):
    def test_features_path_and_export_masks(self):
        import pickle
        from phenalizer import pdo
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(), runner="test")
            self.assertTrue(ss.features_path(p.seg, R1).endswith(f"{R1}__mesmer_v1_features.csv"))
            with self.assertRaises(FileNotFoundError):
                ss.features_path(p.seg, R2)
            with open(os.path.join(p.seg, f"{R2}_features.csv"), "w") as f:        # an old name
                f.write("label\n1\n")
            self.assertTrue(ss.features_path(p.seg, R2).endswith(f"{R2}_features.csv"))
            with open(os.path.join(p.pickles, f"seg_output_{R2}.pickle"), "wb") as f:     # old format, old name
                pickle.dump({"masks": np.ones((1, 4, 4), np.int32), "img_ref": np.zeros((2, 4, 4))}, f)
            out = os.path.join(tmp, "masks")
            self.assertEqual(sorted(pdo.export_masks(p.pickles, out, verbose=False)), [R1, R2])
            with np.load(os.path.join(out, f"{R1}_masks.npz")) as z:                     # from the masks npz
                self.assertTrue(np.array_equal(z["masks"], np.arange(12).reshape(3, 4)))
            with np.load(os.path.join(out, f"{R2}_masks.npz")) as z:                     # from the pickle
                self.assertEqual(z["masks"].shape, (4, 4))
            with open(os.path.join(p.pickles, f"seg_output_{R1}__mesmer_v1.pickle"), "wb") as f:
                pickle.dump({"masks": np.ones((4, 4), np.int32)}, f)
            with self.assertRaisesRegex(ValueError, "several masks files"):
                pdo.export_masks(p.pickles, out, overwrite=True, verbose=False)

    def test_masks_roundtrip_exact(self):
        with tempfile.TemporaryDirectory() as tmp:
            m = np.random.default_rng(0).integers(0, 5000, (1, 37, 53)).astype(np.int32)
            path = os.path.join(tmp, "m.npz")
            ss.save_masks(path, {"masks": m, "img_ref": np.zeros((3, 37, 53)), "masks_nuclei": None})
            got = ss.load_masks(path)
            self.assertEqual(sorted(got), ["masks"])
            self.assertEqual(got["masks"].dtype, np.int32)
            self.assertTrue(np.array_equal(got["masks"], m[0]))
            with self.assertRaises(ss.SegStateError):
                ss.save_masks(path, {"img_ref": m})

    def test_overlay_half_size_back_to_full(self):
        with tempfile.TemporaryDirectory() as tmp:
            ov = np.zeros((1, 5, 7, 3), np.float32)
            ov[0, 2, :, 1] = 1.0                                  # a 1-px line: kept (fainter), not dropped
            ov[0, :, 6, 0] = 1.0                                  # the odd last column
            path = os.path.join(tmp, "o.npz")
            ss.save_overlay(path, ov)
            with np.load(path) as z:
                self.assertEqual(z["overlay"].shape, (3, 4, 3))
                self.assertEqual(z["overlay"].dtype, np.uint8)
            full = ss.load_overlay(path)
            self.assertEqual(full.shape, (5, 7, 3))
            self.assertTrue((full[2, :6, 1] == 128).all(), full[:, :, 1])
            self.assertTrue((full[:, 6, 0] == 255).all())       # edge padding: full value at the odd edge


class TestZeroCellsAndShape(unittest.TestCase):
    def test_zero_cells_is_a_valid_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            res, _ = ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(empty_table=True, zero_mask=True), runner="t")
            ss.run_region(p.ctx(), T2, "mesmer_v1", fake_segment(), runner="t")
            self.assertEqual(res, "done")
            self.assertEqual(ss.read_record(p.seg, R1)["cells"], 0)
            self.assertEqual(ss.region_status(p.ctx(), T1, "mesmer_v1").state, ss.UP_TO_DATE)
            warned = []
            out = ss.files_for_03(p.ctx(), warn=warned.append)
            self.assertEqual(sorted(out), [R2])                              # left out of 03.1, with a warning
            self.assertTrue(any("no cells" in w and R1 in w for w in warned), warned)

    def test_empty_table_with_cells_in_the_mask_still_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            with self.assertRaisesRegex(ss.SegStateError, "empty feature table"):
                ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(empty_table=True), runner="t")
            self.assertEqual(ss.region_status(p.ctx(), T1, "mesmer_v1").state, ss.FAILED)

    def test_shape_read_once_while_the_crop_is_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(), runner="t")
            calls, real = [], ss._shape
            ss._shape = lambda path: calls.append(path) or real(path)
            try:
                self.assertEqual(ss.region_status(p.ctx(), T1, "mesmer_v1").state, ss.UP_TO_DATE)
                self.assertEqual(calls, [])                                   # recorded shape reused
                path = os.path.join(p.crops, T1)
                st = os.stat(path)
                os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))   # "changed": read again
                ss.region_status(p.ctx(), T1, "mesmer_v1")
                self.assertEqual(len(calls), 1)
            finally:
                ss._shape = real


class TestPickleFormat(unittest.TestCase):
    def test_v2_set_in_pickle_format_is_out_of_date_and_replaced(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(), runner="test")
            f = ss.set_files(p.seg, p.pickles, R1, "mesmer_v1")
            for k in ("masks", "overlay"):                       # as a set written before the slim files
                os.remove(f[k])
            for k in ("seg_output", "overlay_pickle"):
                with open(f[k], "wb") as fh:
                    fh.write(b"old")
            st = ss.region_status(p.ctx(), T1, "mesmer_v1")
            self.assertEqual(st.state, ss.OUT_OF_DATE)
            self.assertIn("old file format", st.reasons[0])
            res, _ = ss.run_region(p.ctx(), T1, "mesmer_v1", fake_segment(), runner="test")
            self.assertEqual(res, "done")
            self.assertFalse(os.path.exists(f["seg_output"]) or os.path.exists(f["overlay_pickle"]))
            self.assertEqual(ss.region_status(p.ctx(), T1, "mesmer_v1").state, ss.UP_TO_DATE)


class TestRunnerHelpers(unittest.TestCase):
    def test_sbatch_command(self):
        rn = _runner()
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            lst = os.path.join(tmp, "l.txt")
            with open(lst, "w") as f:
                f.write(f"{T1}\n{T2}\n")
            cmd = rn.sbatch_command(p.ctx(), lst, "/x/logs", "/x/proj", worktree="/x/wt")
            self.assertIn("--array=1-2%20", cmd)
            self.assertNotIn("--partition", cmd)
            self.assertIn("PROJECT=/x/proj", cmd)
            p.write_settings(seg=SEG.replace("  active:", "  slurm: {partition: cpu, constraint: icelake, "
                                                         "threads: 16, mem: 64G}\n  active:"))
            cmd = rn.sbatch_command(p.ctx(), lst, "/x/logs", "/x/proj", worktree="/x/wt")
            for s in ("--partition=cpu", "--constraint=icelake", "--cpus-per-task=16", "--mem=64G", "THREADS=16"):
                self.assertIn(s, cmd)

    def test_machine_check(self):
        rn = _runner()
        recs = {f"r{i}": {"cpu_model": "Xeon A", "threads": {"tf_intra_op": 8}} for i in range(4)}
        ok, lines = rn.machine_check(recs)
        self.assertTrue(ok, lines)
        recs["r9"] = {"cpu_model": "EPYC B", "threads": {"tf_intra_op": 16}}
        ok, lines = rn.machine_check(recs)
        self.assertFalse(ok)
        self.assertTrue(any("OUTLIER CPU model EPYC B" in line and "r9" in line for line in lines), lines)
        self.assertTrue(any("OUTLIER thread count 16" in line for line in lines), lines)

    def test_list_and_status(self):
        rn = _runner()
        with tempfile.TemporaryDirectory() as tmp:
            p = Project(tmp)
            ctx = p.ctx()
            lst = os.path.join(tmp, "l.txt")
            df = quiet(rn.list_regions, ctx, lst)
            self.assertEqual(list(df.state), [ss.TODO, ss.TODO])
            ss.run_region(ctx, T1, "mesmer_v1", fake_segment(), runner="test")
            df = quiet(rn.list_regions, ctx, lst, todo=True)
            self.assertEqual(open(lst).read().split(), [T2])
            with open(lst, "w") as f:
                f.write(f"{T1}\n{T2}\n")
            df, ok = quiet(rn.status, ctx, lst)
            self.assertFalse(ok)
            self.assertEqual(list(df.state), [ss.UP_TO_DATE, ss.TODO])


if __name__ == "__main__":
    unittest.main()
