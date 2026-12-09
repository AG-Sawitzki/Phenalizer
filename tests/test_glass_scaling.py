"""Tissue finding (notebook 01), 2026-12-09: glass-referenced scaling and regions outside the regions spec.

* extract.tissue_find_image: ``minmax`` (default) is the old image exactly; with ``glass`` the glass level of a
  slide with a not-recorded (exactly 0) block lands where it lands on a slide without one, minmax shifts it.
* glass anchor (follow-up): 1 = the median of the tissue, so one very bright control punch does not push the
  other punches down; the overview plot in glass mode (gamma 0.5, fixed range, log histogram, cut-off lines).
* the region preview / box map draw regions outside the slide's ``regions`` spec grey: an excluded speck that
  overlaps a punch makes nothing red.
"""
import contextlib
import io
import os
import tempfile
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tifffile  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from PIL import Image  # noqa: E402
from skimage.exposure import rescale_intensity  # noqa: E402
from skimage.filters import gaussian  # noqa: E402
from skimage.transform import downscale_local_mean  # noqa: E402

from phenalizer import extract as ex  # noqa: E402

F = 8          # downscale factor
SIGMA = 1
GLASS, TISSUE = 1000, 5000


def slide(zero_block=False, n_punches=2, seed=0):
    """Full-resolution composite 256 x 384: glass ~1000 with noise, bright square punches, optionally a
    not-recorded block (exactly 0) on the right, as on a slide scanned punch by punch."""
    rng = np.random.default_rng(seed)
    im = rng.normal(GLASS, 40, (256, 384)).clip(1, None)
    for k in range(n_punches):
        y0, x0 = 40 + (k % 2) * 120, 40 + (k // 2) * 100
        im[y0:y0 + 64, x0:x0 + 64] = rng.normal(TISSUE, 150, (64, 64))
    if zero_block:
        im[:, 256:] = 0
    return im.astype(np.uint16)


GLASS_PX = (slice(4, 26), slice(18, 22))    # downscaled px between the punches: glass only


class TissueFindImage(unittest.TestCase):
    def test_minmax_is_the_old_image(self):
        im = slide(zero_block=True)
        got, recorded, info = ex.tissue_find_image(im, F, SIGMA)
        old = rescale_intensity(gaussian(downscale_local_mean(im, (F, F)), sigma=SIGMA), out_range=(0, 1))
        np.testing.assert_array_equal(got, old)
        self.assertTrue(recorded.all())
        self.assertEqual(info, {"normalise": "minmax"})

    def test_minmax_shifts_the_glass_glass_does_not(self):
        whole, punchwise = slide(), slide(zero_block=True)
        mm_whole = ex.tissue_find_image(whole, F, SIGMA, "minmax")[0][GLASS_PX].mean()
        mm_punch = ex.tissue_find_image(punchwise, F, SIGMA, "minmax")[0][GLASS_PX].mean()
        # minmax: the zeros become 0, so the glass of the punch-wise slide moves up to ~ 1000 / 5000
        self.assertLess(mm_whole, 0.05)
        self.assertGreater(mm_punch - mm_whole, 0.1)

        g_whole, rec_whole, info_w = ex.tissue_find_image(whole, F, SIGMA, "glass")
        g_punch, rec_punch, info_p = ex.tissue_find_image(punchwise, F, SIGMA, "glass")
        self.assertLess(abs(g_whole[GLASS_PX].mean() - g_punch[GLASS_PX].mean()), 0.01)
        self.assertLess(g_punch[GLASS_PX].mean(), 0.02)
        self.assertAlmostEqual(info_w["glass"], info_p["glass"], delta=10)
        self.assertAlmostEqual(info_w["glass"], GLASS, delta=20)
        # punch centres near 1 on both
        self.assertGreater(g_whole[8:12, 8:12].mean(), 0.9)
        self.assertGreater(g_punch[8:12, 8:12].mean(), 0.9)
        # the not-recorded block: False in the mask and 0 in the image
        self.assertTrue(rec_whole.all())
        self.assertFalse(rec_punch[:, 32:].any())
        self.assertTrue(rec_punch[:, :32].all())
        self.assertTrue((g_punch[:, 32:] == 0).all())
        self.assertAlmostEqual(info_p["recorded_share"], 2 / 3, places=3)

    def test_glass_does_not_depend_on_the_tissue_share(self):
        few = ex.tissue_find_image(slide(n_punches=1), F, SIGMA, "glass")[2]
        many = ex.tissue_find_image(slide(n_punches=6), F, SIGMA, "glass")[2]
        # within 1% of the tissue-glass range (6 punches = a quarter of the slide; the Gaussian rims of the
        # punches fall into the lower Otsu class and lift its median a little)
        self.assertAlmostEqual(few["glass"], many["glass"], delta=0.01 * (TISSUE - GLASS))
        self.assertAlmostEqual(few["anchor"], many["anchor"], delta=150)

    def test_recorded_blocks(self):
        im = np.ones((20, 19), np.uint16)
        im[0:8, 0:8] = 0               # block (0, 0) all 0
        im[8:16, 0:3] = 0              # block (1, 0): 24 of 64 are 0 -> still recorded
        nonzero, size = ex.recorded_blocks(im, F)
        self.assertEqual(nonzero.shape, downscale_local_mean(im, (F, F)).shape)
        self.assertEqual(size.tolist(), [[64, 64, 24], [64, 64, 24], [32, 32, 12]])   # edge blocks are smaller
        self.assertEqual(nonzero[0, 0], 0)
        self.assertEqual(nonzero[1, 0], 40)
        _, recorded, _ = ex.tissue_find_image(im * 1000 + (im > 0), F, 0.5, "glass")
        self.assertFalse(recorded[0, 0])
        self.assertTrue(recorded[1, 0])

    def test_glass_level(self):
        rng = np.random.default_rng(1)
        v = np.concatenate([rng.normal(100, 5, 9000), rng.normal(900, 50, 1000)])
        glass, otsu = ex.glass_level(v)
        self.assertAlmostEqual(glass, 100, delta=2)
        self.assertGreater((v[:9000] <= otsu).mean(), 0.99)   # the threshold lies in the gap
        self.assertTrue((v[9000:] > otsu).all())

    def test_bright_control_punch_does_not_set_the_scale(self):
        im = slide(n_punches=4).astype(float)
        im[40:104, 260:324] = 5 * TISSUE          # one control punch, 5x as bright as the others
        image, _, info = ex.tissue_find_image(im.astype(np.uint16), F, SIGMA, "glass")
        # the ordinary punch centres stay near 1 (with a 99.5th-percentile anchor they were ~0.2)
        for y, x in ((8, 8), (23, 8), (8, 20), (23, 20)):
            self.assertGreater(image[y - 1:y + 2, x - 1:x + 2].mean(), 0.8)
        self.assertLess(info["anchor"], 1.1 * TISSUE)
        self.assertGreater(info["anchor"], GLASS)
        self.assertTrue(0.3 < info["tissue_at_1"] < 0.7, info["tissue_at_1"])   # the median: about half at 1
        self.assertEqual(set(info), {"normalise", "glass", "anchor", "otsu", "recorded_share", "tissue_at_1"})
        self.assertLessEqual(image.max(), 1.0)

    def test_unknown_normalise(self):
        with self.assertRaisesRegex(ValueError, "normalise"):
            ex.tissue_find_image(slide(), F, SIGMA, "zscore")


def _frame(blocks):
    """tissueframe (tissue, y, x, region1) from {region: (y0, y1, x0, x1)} filled rectangles (inclusive)."""
    rows = []
    for t, (region, (y0, y1, x0, x1)) in enumerate(blocks.items(), start=1):
        yy, xx = np.mgrid[y0:y1 + 1, x0:x1 + 1]
        rows.append(pd.DataFrame({"tissue": t, "y": yy.ravel(), "x": xx.ravel(), "region1": region}))
    return pd.concat(rows, ignore_index=True)


RED = (255, 60, 60)


class ExcludedRegions(unittest.TestCase):
    """Punch 1 (selected), a speck 2 touching it (excluded, "1,3"), punch 3 apart (selected)."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = self.tmp.name
        self.qptiff = os.path.join(self.out, "20260101_run_TMA4_Scan1.er.qptiff")
        tifffile.imwrite(self.qptiff, slide(n_punches=4)[None].repeat(2, axis=0))
        self.tf = _frame({1: (5, 12, 5, 12), 2: (12, 14, 12, 14), 3: (20, 27, 30, 37)})

    def tearDown(self):
        plt.close("all")
        self.tmp.cleanup()

    def preview(self, selected):
        with tifffile.TiffFile(self.qptiff) as tif:
            return ex.write_region_preview(tif, self.tf, "region1", F, 2, "s", self.out, selected=selected)

    def test_preview_excluded_speck_is_not_red(self):
        csv, png = self.preview(selected={1, 3})
        df = pd.read_csv(csv).fillna("")
        self.assertEqual(df.region_id.tolist(), [1, 2, 3])
        self.assertEqual(df.selected.tolist(), [True, False, True])
        self.assertEqual(df["flags"].tolist(), ["", "", ""])
        rgb = np.asarray(Image.open(png).convert("RGB"))
        self.assertFalse((rgb == RED).all(axis=2).any(), "red pixels in the preview")
        self.assertTrue((rgb == (150, 150, 150)).all(axis=2).any(), "no grey outline of the excluded speck")

    def test_preview_all_selected_flags_the_overlap(self):
        csv, png = self.preview(selected=None)
        df = pd.read_csv(csv).fillna("")
        self.assertEqual(df.selected.tolist(), [True, True, True])
        self.assertEqual(df["flags"].tolist(), ["overlap:2", "overlap:1", ""])
        rgb = np.asarray(Image.open(png).convert("RGB"))
        self.assertTrue((rgb == RED).all(axis=2).any())

    def test_region_previews_reads_the_spec(self):
        pd_table = pd.DataFrame({"idx": [0], "region_spec": ["1-3,!2"]})
        ex.region_previews([self.qptiff], {0: self.tf}, self.out, "region1", F, 2, region_specs=pd_table)
        df = pd.read_csv(os.path.join(self.out, "20260101_run_TMA4_Scan1.er_region_preview.csv")).fillna("")
        self.assertEqual(df.selected.tolist(), [True, False, True])
        self.assertEqual(df["flags"].tolist(), ["", "", ""])

    def test_box_map_excluded_grey(self):
        images = {os.path.basename(self.qptiff): np.random.default_rng(0).random((40, 60))}
        cut = pd.DataFrame({"idx": [0], "lower_cutoff": [0.1], "upper_cutoff": [0.3]})
        _, boxes = ex.plot_region_box_map([self.qptiff], images, {0: self.tf}, cut, self.out, "m_all_TMA.png",
                                          show=True, region_specs={0: "1-3,!2"})
        self.assertEqual(boxes.selected.tolist(), [True, False, True])
        ax = plt.gcf().axes[0]
        cols = {t.get_text(): t.get_color() for t in ax.texts}
        self.assertTrue(matplotlib.colors.same_color(cols["2"], ex.EXCLUDED_COLOR))
        self.assertTrue(matplotlib.colors.same_color(cols["1"], ex.BOX_COLOR))
        edge = [p.get_edgecolor() for p in ax.patches if isinstance(p, Rectangle)]
        self.assertEqual(sum(matplotlib.colors.same_color(e, ex.EXCLUDED_COLOR) for e in edge), 1)
        self.assertIn("TMA4 | 2 selected, 1 excluded (grey)", ax.get_title())

    def test_selected_ids(self):
        self.assertEqual(ex.selected_ids(None, 0, [1, 2, 3]), {1, 2, 3})
        self.assertEqual(ex.selected_ids({1: "1-3"}, 0, [1, 2, 3]), {1, 2, 3})     # slide without spec: all
        self.assertEqual(ex.selected_ids({0: "1-9,!2"}, 0, [1, 2, 3]), {1, 3})

    def test_stretch_ignores_zeros(self):
        im = np.r_[np.zeros(500), np.linspace(0.2, 0.4, 500)]
        out = ex.stretch(im, gamma=1)
        self.assertAlmostEqual(np.median(out[500:]), 0.5, delta=0.02)   # glass and tissue use the full range


class SettingsKey(unittest.TestCase):
    def test_normalise_values(self):
        with tempfile.TemporaryDirectory() as d:
            boot = os.path.join(d, "boot.yaml")      # phenalizer.settings loads a settings.yaml on import
            with open(boot, "w") as f:
                f.write("project: {}\n")
            os.environ.setdefault("PHENALIZER_SETTINGS", boot)
            with contextlib.redirect_stdout(io.StringIO()):
                from phenalizer.settings import Settings, SettingsError
            p = os.path.join(d, "settings.yaml")
            for value, ok in (("glass", True), ("minmax", True), ("zscore", False)):
                with open(p, "w") as f:
                    f.write(f"tissue_extraction:\n  channels: [DAPI]\n  normalise: {value}\n")
                if ok:
                    self.assertEqual(Settings(p)["tissue_extraction"]["normalise"], value)
                else:
                    with self.assertRaisesRegex(SettingsError, "normalise"):
                        Settings(p)
            with open(p, "w") as f:
                f.write("tissue_extraction:\n  channels: [DAPI]\n")
            self.assertEqual(Settings(p)["tissue_extraction"]["normalise"], "minmax")


if __name__ == "__main__":
    unittest.main()


class OverviewPlot(unittest.TestCase):
    """utils.tissue_finding_overview_all_files: glass mode plot (gamma 0.5 on 0..1, log histogram over the
    pixels above the glass, cut-off lines); minmax keeps the old plot."""

    @classmethod
    def setUpClass(cls):
        cls.boot = tempfile.TemporaryDirectory()     # phenalizer.utils loads a config and settings on import
        b = cls.boot.name
        with open(os.path.join(b, "settings.yaml"), "w") as f:
            f.write("project: {}\n")
        with open(os.path.join(b, "config.yaml"), "w") as f:
            f.write(f"root_path: {b}/root\ndata_path: {b}/data\n")
        cls.env = {k: os.environ.get(k) for k in ("PHENALIZER_SETTINGS", "PHENALIZER_CONFIG")}
        os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(b, "settings.yaml"))
        os.environ.setdefault("PHENALIZER_CONFIG", os.path.join(b, "config.yaml"))
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                from phenalizer import utils
        except ImportError as e:                                 # pragma: no cover
            raise unittest.SkipTest(f"phenalizer.utils needs spacec: {e}")
        cls.utils = utils

    @classmethod
    def tearDownClass(cls):
        for k, v in cls.env.items():                 # the boot folder is removed: do not leave it in the env
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        cls.boot.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.files = []
        for k, name in enumerate(("20260101_run_TMA1_Scan1.er", "20260101_run_TMA2_Scan1.er")):
            path = os.path.join(d, name + ".qptiff")
            im = slide(n_punches=2 + k, seed=k)
            tifffile.imwrite(path, np.stack([im, im // 2]))
            with open(os.path.join(d, name + "_channelnames.txt"), "w") as fh:
                fh.write("DAPI\nCD3\n")
            self.files.append(path)

    def tearDown(self):
        plt.close("all")
        self.tmp.cleanup()

    def run_overview(self, normalise, cutoff_table=None):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            images = self.utils.tissue_finding_overview_all_files(
                self.files, self.tmp.name, self.tmp.name, ["DAPI", "CD3"], downscale_factor=F, sigma=SIGMA,
                histogram_bins=50, output_filename="find.png", normalise=normalise, cutoff_table=cutoff_table)
        return images, plt.gcf(), out.getvalue()

    def test_glass_plot(self):
        cuts = pd.DataFrame({"idx": [1], "lower_cutoff": [0.05], "upper_cutoff": [0.3]})
        images, fig, out = self.run_overview("glass", cuts)
        self.assertIn("anchor (tissue median)", out)
        self.assertIn("tissue pixels at 1:", out)
        axes = [ax for ax in fig.axes if ax.get_label() != "<colorbar>"]
        img0, hist0, img1, hist1 = axes[:4]
        for ax in (img0, img1):
            norm = ax.images[0].norm
            self.assertEqual((type(norm).__name__, norm.gamma, norm.vmin, norm.vmax), ("PowerNorm", 0.5, 0, 1))
        for ax in (hist0, hist1):
            self.assertEqual(ax.get_yscale(), "log")
            self.assertEqual(ax.get_xlim()[0], 0)
            self.assertTrue(1 < ax.get_xlim()[1] < 1.1)          # the bar at 1 (clipped pixels) is visible
            self.assertTrue(any("of the tissue at 1" in t.get_text() for t in ax.texts))
        # all pixels above the glass are counted, no percentile cut
        name0 = os.path.basename(self.files[0])
        im0, rec0 = images[name0], images.recorded[name0]
        self.assertEqual(sum(p.get_height() for p in hist0.patches), int((rec0 & (im0 > 0)).sum()))
        # cut-off lines only on the slide that has cut-offs
        self.assertEqual(len(hist0.lines), 0)
        self.assertEqual(sorted(l.get_label() for l in hist1.lines), ["lower_cutoff 0.05", "upper_cutoff 0.3"])
        self.assertEqual(sorted(l.get_xdata()[0] for l in hist1.lines), [0.05, 0.3])

    def test_minmax_plot_unchanged(self):
        cuts = pd.DataFrame({"idx": [0], "lower_cutoff": [0.05], "upper_cutoff": [0.3]})
        images, fig, _ = self.run_overview("minmax", cuts)
        hist0 = [ax for ax in fig.axes if ax.get_label() != "<colorbar>"][1]
        self.assertEqual(hist0.get_yscale(), "linear")
        self.assertEqual(len(hist0.lines), 0)
        self.assertEqual(hist0.get_xlabel(), "Intensity (<= 60th pct)")
        im0 = images[os.path.basename(self.files[0])]
        clip = np.percentile(im0[im0 > 0], 60)
        self.assertEqual(sum(p.get_height() for p in hist0.patches), int(((im0 > 0) & (im0 <= clip)).sum()))
