"""phenalizer.membrane: one membrane recipe for the preview, the test segmentation and the batch run (2026-12-02).

The reference functions below are verbatim copies of the code before the fix (the batch function's
combine_channels_with_clipping with use_combined_membrane_threshold=True, and membrane_channel_setup): the new
combine_membrane must give byte-identical images, so regions segmented before (all but each batch's first)
stay identical.
"""
import contextlib
import io
import os
import tempfile
import textwrap
import unittest

import numpy as np

_BOOT = tempfile.TemporaryDirectory()                      # phenalizer.settings loads a settings.yaml on import
with open(os.path.join(_BOOT.name, "settings.yaml"), "w") as _f:
    _f.write("project: {}\n")
os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(_BOOT.name, "settings.yaml"))
with open(os.path.join(_BOOT.name, "config.yaml"), "w") as _f:   # phenalizer.utils imports directories
    _f.write(f"root_path: {_BOOT.name}/root\ndata_path: {_BOOT.name}/data\n")
os.environ.setdefault("PHENALIZER_CONFIG", os.path.join(_BOOT.name, "config.yaml"))
with contextlib.redirect_stdout(io.StringIO()):
    from phenalizer.settings import Settings, SettingsError  # noqa: E402

from phenalizer import membrane as mb  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def _old_normalize(thresholds):
    if thresholds is None:
        thresholds = (0.0, 0.995)
    if np.isscalar(thresholds):
        thresholds = (0.0, float(thresholds))
    low, high = map(float, np.asarray(thresholds, dtype=float).ravel())
    if low > high:
        low, high = high, low
    if any(val > 1.0 for val in (low, high)):
        low /= 100.0
        high /= 100.0
    return low, high


def old_batch_combine(image_dict, channel_list, membrane_config, threshold, eps=1e-6):
    """batch_segment_pickle_plot_then_store's combine_channels_with_clipping before 2026-12-02 (threshold on)."""
    valid_channels = [ch for ch in channel_list if ch in image_dict]
    out = np.zeros(image_dict[valid_channels[0]].shape, dtype=np.float32)
    for ch in valid_channels:
        x = image_dict[ch].astype(np.float32)
        p_low, p_high, weight = membrane_config[ch] if ch in membrane_config else (50, 99.95, 1.0)
        lo, hi = np.percentile(x, [p_low, p_high])
        x_clipped = np.clip(x, lo, hi)
        x_normalized = (x_clipped - lo) / (hi - lo + eps)
        out += weight * x_normalized
    lower_percentile, upper_percentile = _old_normalize(threshold)
    lower_clip, upper_clip = np.percentile(out, [lower_percentile * 100.0, upper_percentile * 100.0])
    out = np.clip(out, lower_clip, upper_clip)
    if upper_clip > lower_clip:
        out = (out - lower_clip) / (upper_clip - lower_clip + eps)
    return np.clip(out, 0, 1)


def old_preview_combine(image_dict, membrane_config, threshold, eps=1e-6):
    """membrane_channel_setup's image before 2026-12-02 (use_combined_membrane_threshold=True)."""
    chans = list(membrane_config)
    combined = np.zeros(image_dict[chans[0]].shape, dtype=np.float32)
    for ch in chans:
        if ch not in image_dict:
            continue
        x = image_dict[ch].astype(np.float32)
        p_low, p_high, weight = membrane_config[ch]
        lo, hi = np.percentile(x, [p_low, p_high])
        combined += weight * ((np.clip(x, lo, hi) - lo) / (hi - lo + eps))
    lower_percentile, upper_percentile = _old_normalize(threshold)
    lower_clip, upper_clip = np.percentile(combined, [lower_percentile * 100.0, upper_percentile * 100.0])
    combined = np.clip(combined, lower_clip, upper_clip)
    if upper_clip > lower_clip:
        combined = (combined - lower_clip) / (upper_clip - lower_clip + eps)
    return np.clip(combined, 0, 1)


def images(seed=0, shape=(257, 311), channels=("DAPI", "CD45", "E-cadherin", "Caveolin", "CD147")):
    rng = np.random.default_rng(seed)
    return {ch: rng.gamma(1.5, 300, size=shape).astype(np.uint16) for ch in channels}


TOPGUT = {"CD45": [80, 99.998, 1.1], "E-cadherin": [80, 99.998, 1.6], "Caveolin": [90, 99.9998, 0.2],
          "CD147": [65, 99.99, 0.6]}


class RecipeTest(unittest.TestCase):
    def test_valid(self):
        r = mb.make_recipe(TOPGUT, [0.5, 0.990], version="mesmer_v1")
        self.assertEqual(list(r["membrane"]), list(TOPGUT))
        self.assertEqual(r["global_threshold"], (0.5, 0.990))
        self.assertEqual(len(r["fingerprint"]), 8)
        self.assertIn("mesmer_v1", mb.recipe_lines(r)[0])

    def test_refused(self):
        bad = [
            ({}, [0.5, 0.99], "no membrane channels"),
            (TOPGUT, None, "global_threshold is missing"),
            (TOPGUT, [0.5, 99.0], "fractions"),            # percent given: refused, not divided by 100 silently
            (TOPGUT, [0.99, 0.5], "fractions"),            # reversed: refused, not swapped
            (TOPGUT, 0.995, "fractions"),                  # a single value: refused
            ({"CD45": [80, 99.9]}, [0, 1], "expected [low percentile"),
            ({"CD45": [99.9, 80, 1]}, [0, 1], "0 <= low < high <= 100"),
            ({"CD45": [80, 99.9, 0]}, [0, 1], "weight must be > 0"),
            ({"CD45": [80, 99.9, True]}, [0, 1], "expected [low percentile"),
        ]
        for membrane, g, msg in bad:
            with self.subTest(membrane=membrane, g=g):
                with self.assertRaises(mb.MembraneRecipeError) as cm:
                    mb.make_recipe(membrane, g)
                self.assertIn(msg, str(cm.exception))

    def test_fingerprint(self):
        a = mb.make_recipe(TOPGUT, [0.5, 0.990])["fingerprint"]
        self.assertEqual(a, mb.make_recipe({k: [float(x) for x in v] for k, v in TOPGUT.items()},
                                           [0.5, 0.99])["fingerprint"])        # 80 == 80.0
        changed = dict(TOPGUT, CD45=[80, 99.998, 1.2])
        self.assertNotEqual(a, mb.make_recipe(changed, [0.5, 0.990])["fingerprint"])
        self.assertNotEqual(a, mb.make_recipe(TOPGUT, [0.5, 0.991])["fingerprint"])
        reordered = dict(reversed(list(TOPGUT.items())))
        self.assertNotEqual(a, mb.make_recipe(reordered, [0.5, 0.990])["fingerprint"])


class CombineTest(unittest.TestCase):
    def quiet(self, *a):
        with contextlib.redirect_stdout(io.StringIO()):
            return mb.combine_membrane(*a)

    def test_identical_to_old_batch_and_preview(self):
        for seed, g in [(0, [0.5, 0.990]), (1, [0.90, 0.999]), (2, [0, 1]), (3, [0.0, 0.995])]:
            d = images(seed)
            r = mb.make_recipe(TOPGUT, g)
            new = self.quiet(d, r)
            self.assertEqual(new.dtype, np.float32)
            np.testing.assert_array_equal(new, old_batch_combine(dict(d), list(TOPGUT), TOPGUT, tuple(g)))
            np.testing.assert_array_equal(new, old_preview_combine(dict(d), TOPGUT, tuple(g)))
            self.assertGreaterEqual(new.min(), 0)
            self.assertLessEqual(new.max(), 1)

    def test_missing_channel_stops(self):
        d = images(channels=("DAPI", "CD45"))
        with self.assertRaises(mb.MembraneRecipeError) as cm:
            self.quiet(d, mb.make_recipe(TOPGUT, [0.5, 0.99]))
        self.assertIn("E-cadherin", str(cm.exception))

    def test_md5(self):
        d = images()
        r = mb.make_recipe(TOPGUT, [0.5, 0.99])
        self.assertEqual(mb.image_md5(self.quiet(d, r)), mb.image_md5(self.quiet(images(), r)))
        self.assertNotEqual(mb.image_md5(self.quiet(d, r)),
                            mb.image_md5(self.quiet(d, mb.make_recipe(TOPGUT, [0.5, 0.98]))))


class SettingsRecipeTest(unittest.TestCase):
    def settings(self, text):
        d = tempfile.mkdtemp()
        path = os.path.join(d, "settings.yaml")
        with open(path, "w") as f:
            f.write(textwrap.dedent(text))
        with contextlib.redirect_stdout(io.StringIO()):
            return Settings(path)

    YAML = """\
        segmentation:
          active: mesmer_v1
          versions:
            mesmer_v1:
              global_threshold: [0.5, 0.990]
              membrane:
                CD45: [80, 99.998, 1.1]
                E-cadherin: [80, 99.998, 1.6]
        """

    def test_recipe_and_record(self):
        s = self.settings(self.YAML)
        r = s.membrane_recipe()
        self.assertEqual(r["version"], "mesmer_v1")
        self.assertEqual(r["membrane"], {"CD45": (80, 99.998, 1.1), "E-cadherin": (80, 99.998, 1.6)})
        out = tempfile.mkdtemp()
        rec = s.save_segmentation_record(out)
        with open(rec) as f:
            self.assertIn(f"membrane_recipe: {r['fingerprint']}", f.read())

    def test_missing_threshold_stops(self):
        s = self.settings(self.YAML.replace("              global_threshold: [0.5, 0.990]\n", ""))
        with self.assertRaises(SettingsError) as cm:
            s.membrane_recipe()
        self.assertIn("global_threshold is missing", str(cm.exception))

    def test_check_unchanged(self):
        s = self.settings(self.YAML)
        r = s.membrane_recipe()
        mb.check_unchanged(r, s)
        with open(s.path, "w") as f:
            f.write(textwrap.dedent(self.YAML).replace("1.1]", "1.2]"))
        s.reload()
        with self.assertRaises(mb.MembraneRecipeError) as cm:
            mb.check_unchanged(r, s)
        self.assertIn("Re-run the membrane setup cell", str(cm.exception))

    def test_project_settings_load(self):
        for name in ("test_run", "TopGut_Secondments_Pim"):
            p = os.path.join(REPO, "projects", name, "settings.yaml")
            if os.path.exists(p):
                with self.subTest(project=name), contextlib.redirect_stdout(io.StringIO()):
                    r = Settings(p).membrane_recipe()
                    self.assertTrue(r["membrane"])


class InstallTest(unittest.TestCase):
    """utils.install_membrane_recipe: SPACEc's three combine_channels references all build the recipe's image."""

    @classmethod
    def setUpClass(cls):
        try:
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                from phenalizer import utils
                import spacec.plotting._segmentation as plot_mod
                import spacec.tools._segmentation as tools_mod
                import spacec._shared.segmentation as shared_mod
        except Exception as e:  # pragma: no cover - environment without SPACEc
            raise unittest.SkipTest(f"SPACEc not importable: {e}")
        cls.utils, cls.mods = utils, (plot_mod, tools_mod, shared_mod)

    def test_all_three_replaced_and_same_image(self):
        r = mb.make_recipe(TOPGUT, [0.5, 0.990])
        with contextlib.redirect_stdout(io.StringIO()):
            fn = self.utils.install_membrane_recipe(r)
            for m in self.mods:
                self.assertIs(m.combine_channels, fn)
            d = images()
            out = self.mods[1].combine_channels(dict(d), list(TOPGUT), "segmentation_channel")
        np.testing.assert_array_equal(out["segmentation_channel"], old_batch_combine(d, list(TOPGUT), TOPGUT,
                                                                                    (0.5, 0.990)))
        self.assertEqual(self.utils.installed_membrane_image()["md5"], mb.image_md5(out["segmentation_channel"]))

    def test_other_channel_list_stops(self):
        r = mb.make_recipe(TOPGUT, [0.5, 0.990])
        with contextlib.redirect_stdout(io.StringIO()):
            fn = self.utils.install_membrane_recipe(r)
        with self.assertRaises(mb.MembraneRecipeError):
            fn(images(), ["CD45"], "segmentation_channel")

    def test_failed_segmentation_stops(self):
        with self.assertRaises(RuntimeError) as cm:
            self.utils.check_segmentation_output(None, "x_reg001.tif")
        self.assertIn("models/Mesmer_model", str(cm.exception))
        self.assertEqual(self.utils.check_segmentation_output({"masks": 1}, "x"), {"masks": 1})

    def test_old_arguments_refused(self):
        with self.assertRaises(TypeError) as cm:
            self.utils.batch_segment_pickle_plot_then_store(
                tif_files=[], tissue_extract_dir_01="", data_path="", segmentation_dir_02=tempfile.mkdtemp(),
                pickle_dir=tempfile.mkdtemp(), recipe=mb.make_recipe(TOPGUT, [0, 1]), membrane_config=TOPGUT)
        self.assertIn("recipe=settings.membrane_recipe()", str(cm.exception))


if __name__ == "__main__":
    unittest.main()
