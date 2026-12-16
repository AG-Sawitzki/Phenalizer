"""Pre-TopGut options (ported 2026-12-10 from feature/pre-topgut-fixes): settings keys and the Mesmer model folder.

* preprocessing.qc2_markers (default [] = QC2 skipped), subsample_seed (42), bright_cells remove | flag (remove);
  absent = today's results;
* mesmer_model_dir in the config (one model folder per machine), checked before any region is segmented; absent =
  "./models" (models/ in the project folder), SPACEc's own default.

    PYTHONPATH=. python -m unittest discover -s tests -p test_pre_topgut.py
"""
import contextlib
import io
import os
import tempfile
import textwrap
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
_BOOT = tempfile.TemporaryDirectory()                      # phenalizer.settings loads a settings.yaml on import
with open(os.path.join(_BOOT.name, "settings.yaml"), "w") as _f:
    _f.write("project: {}\n")
os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(_BOOT.name, "settings.yaml"))
with contextlib.redirect_stdout(io.StringIO()):
    from phenalizer.settings import Settings, SettingsError  # noqa: E402
from phenalizer import segmentation, segstate  # noqa: E402


def settings(text):
    d = tempfile.mkdtemp()
    p = os.path.join(d, "settings.yaml")
    with open(p, "w") as f:
        f.write(textwrap.dedent(text))
    return Settings(p)


class PreprocessingKeys(unittest.TestCase):
    def test_defaults_when_absent(self):
        pp = settings("project: {}\n")["preprocessing"]
        self.assertEqual((pp["qc2_markers"], pp["subsample_seed"], pp["bright_cells"]), ([], 42, "remove"))

    def test_values(self):
        pp = settings("""\
            preprocessing:
              qc2_markers: [CD45, "Tn antigen"]
              subsample_seed: 7
              bright_cells: flag
            """)["preprocessing"]
        self.assertEqual((pp["qc2_markers"], pp["subsample_seed"], pp["bright_cells"]),
                         (["CD45", "Tn antigen"], 7, "flag"))
        self.assertEqual(settings("preprocessing: {qc2_markers: null}\n")["preprocessing"]["qc2_markers"], [])

    def test_bad_values_stop(self):
        for text, word in (("preprocessing: {bright_cells: keep}\n", "bright_cells"),
                           ("preprocessing: {subsample_seed: -1}\n", "subsample_seed"),
                           ("preprocessing: {subsample_seed: 1.5}\n", "subsample_seed"),
                           ("preprocessing: {subsample_seed: true}\n", "subsample_seed"),
                           ("preprocessing: {qc2_markers: CD45}\n", "qc2_markers"),
                           ("preprocessing: {qc2_markers: [1, 2]}\n", "qc2_markers")):
            with self.assertRaises(SettingsError, msg=text) as cm:
                settings(text)
            self.assertIn(word, str(cm.exception))

    def test_bright_flag_in_clustering_exclude(self):
        import pandas as pd
        s = settings("clustering: {exclude: {bright_flag: [1]}}\n")
        obs = pd.DataFrame({"bright_flag": [0, 1, 0, 1]})
        self.assertEqual(s.cluster_exclude_mask(obs).tolist(), [True, False, True, False])   # cells kept


class MesmerModelDir(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.model = os.path.join(self.tmp.name, "models_of_this_machine")
        os.makedirs(os.path.join(self.model, "Mesmer_model", "MultiplexSegmentation"))

    def tearDown(self):
        self.tmp.cleanup()

    def test_config_folder(self):
        self.assertEqual(segmentation.check_mesmer_model(self.model), self.model)
        with self.assertRaises(segmentation.SegmentationError) as cm:
            segmentation.check_mesmer_model(os.path.join(self.tmp.name, "nothing"))
        self.assertIn("mesmer_model_dir of the config file", str(cm.exception))

    def test_absent_is_models_in_the_project_folder(self):
        cwd = os.getcwd()
        try:
            os.chdir(self.tmp.name)
            with self.assertRaises(segmentation.SegmentationError) as cm:
                segmentation.check_mesmer_model(None)
            self.assertIn("models/Mesmer_model", str(cm.exception))
            os.makedirs(os.path.join("models", "Mesmer_model", "MultiplexSegmentation"))
            self.assertEqual(segmentation.check_mesmer_model(None), "./models")   # SPACEc's own default, as before
        finally:
            os.chdir(cwd)

    def test_context_from_directories(self):
        class D:
            segmentation_dir_02 = pickle_dir = tissue_extract_dir_01 = data_path = root_path = self.tmp.name
        self.assertIsNone(segstate.Context.from_directories(D, None).mesmer_model_dir)
        D.mesmer_model_dir = self.model
        self.assertEqual(segstate.Context.from_directories(D, None).mesmer_model_dir, self.model)

    def test_checked_before_any_region(self):
        ctx = segstate.Context(None, self.tmp.name, self.tmp.name, self.tmp.name, self.tmp.name,
                               mesmer_model_dir=os.path.join(self.tmp.name, "nothing"))
        tifs = ["S_reg001.tif", "S_reg002.tif"]
        with mock.patch.object(segmentation, "plan", return_value=({"S_reg001": "v1", "S_reg002": "v1"},
                                                                   {"v1": {"version": "v1"}})), \
                mock.patch.object(segstate, "run_region") as run, \
                mock.patch.object(segstate, "write_version_records", return_value=[]) as rec:
            with self.assertRaises(segmentation.SegmentationError):
                segmentation.segment_regions(ctx, tifs, runner="test", verbose=False)
            run.assert_not_called()
            rec.assert_not_called()
            # with the model there: every region gets the folder as model_path
            ctx.mesmer_model_dir = self.model
            run.return_value = ("skipped", segstate.Status("S_reg001", "v1", segstate.UP_TO_DATE))
            with mock.patch.object(segmentation, "_segment_fn", wraps=segmentation._segment_fn) as fn:
                segmentation.segment_regions(ctx, tifs, runner="test", verbose=False)
            self.assertEqual(fn.call_args.args[2], self.model)
            self.assertEqual(run.call_count, 2)


if __name__ == "__main__":
    unittest.main()
