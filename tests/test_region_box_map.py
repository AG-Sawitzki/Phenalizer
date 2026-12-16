"""phenalizer.extract.plot_region_box_map: the box map of notebook 01's detection (2026-12-07).

A synthetic tissueframe with two regions and known pixel extents: the boxes, labels, title and files must
follow from it; map_slides draws only the named slide into region_maps_<name>.png.
Also the region map written after cropping (write_region_map): box colours per flag and the legend.
"""
import os
import tempfile
import unittest
from unittest import mock

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tifffile  # noqa: E402
from PIL import Image  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from phenalizer import extract as ex  # noqa: E402

FILES = ["/data/20260101_run_TMA1_Scan1.er.qptiff", "/data/20260102_run_TMA10_Scan1.er.qptiff"]


def _frame(blocks):
    """tissueframe (tissue, y, x, region1) from {region: (y0, y1, x0, x1)} filled rectangles (inclusive)."""
    rows = []
    for t, (region, (y0, y1, x0, x1)) in enumerate(blocks.items(), start=1):
        yy, xx = np.mgrid[y0:y1 + 1, x0:x1 + 1]
        rows.append(pd.DataFrame({"tissue": t, "y": yy.ravel(), "x": xx.ravel(), "region1": region}))
    return pd.concat(rows, ignore_index=True)


class BoxMap(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = self.tmp.name
        rng = np.random.default_rng(0)
        self.images = {os.path.basename(f): rng.random((60, 80)) * 0.05 for f in FILES}
        # region 1 is an L-shape (box = its extent, not a centroid square), region 2 a rectangle
        tf0 = _frame({1: (5, 20, 10, 15), 2: (30, 50, 40, 70)})
        tf0 = pd.concat([tf0, _frame({1: (18, 20, 10, 30)})], ignore_index=True)
        self.frames = {0: tf0, 1: _frame({1: (2, 9, 3, 8), 2: (40, 55, 60, 75)})}
        self.cutoffs = pd.DataFrame({"idx": [0, 1], "lower_cutoff": [0.003, 0.002],
                                     "upper_cutoff": [0.03, 0.045]})

    def tearDown(self):
        plt.close("all")
        self.tmp.cleanup()

    def _draw(self, **kw):
        return ex.plot_region_box_map(FILES, self.images, self.frames, self.cutoffs, self.out,
                                      "run_region_maps_all_TMA.png", show=True, **kw)

    def test_boxes_labels_and_file(self):
        png, boxes = self._draw()
        self.assertEqual(png, os.path.join(self.out, "run_region_maps_all_TMA.png"))
        self.assertTrue(os.path.getsize(png) > 0)
        got = {(r.idx, r.region): (r.x0, r.x1, r.y0, r.y1) for r in boxes.itertuples()}
        self.assertEqual(got, {(0, 1): (10, 30, 5, 20), (0, 2): (40, 70, 30, 50),
                               (1, 1): (3, 8, 2, 9), (1, 2): (60, 75, 40, 55)})

        axes = plt.gcf().axes
        self.assertEqual(len(axes), 2)
        ax = axes[0]
        rects = sorted((p.get_x(), p.get_y(), p.get_width(), p.get_height())
                       for p in ax.patches if isinstance(p, Rectangle))
        # pixel edges: box from (x0 - 0.5, y0 - 0.5), width x1 - x0 + 1
        self.assertEqual(rects, [(9.5, 4.5, 21, 16), (39.5, 29.5, 31, 21)])
        self.assertTrue(all(matplotlib.colors.same_color(p.get_edgecolor(), "cyan") for p in ax.patches))
        self.assertEqual(sorted(t.get_text() for t in ax.texts), ["1", "2"])
        self.assertIn("TMA1 | 2 regions | cut-off 0.003 / 0.03", ax.get_title())
        self.assertIn("TMA10 | 2 regions | cut-off 0.002 / 0.045", axes[1].get_title())

    def test_labels_follow_region1(self):
        # labels are the region1 numbers (the crop numbers), not 1..N or the watershed 'tissue' ids
        self.frames[0]["region1"] = self.frames[0]["region1"].map({1: 7, 2: 3})
        _, boxes = self._draw()
        self.assertEqual(sorted(boxes[boxes.idx == 0].region), [3, 7])
        self.assertEqual(sorted(t.get_text() for t in plt.gcf().axes[0].texts), ["3", "7"])

    def test_map_slides(self):
        png, boxes = self._draw(map_slides=["TMA1"])          # TMA1 must not pick TMA10
        self.assertEqual(os.path.basename(png), "run_region_maps_TMA1.png")
        self.assertTrue(os.path.exists(png))
        self.assertFalse(os.path.exists(os.path.join(self.out, "run_region_maps_all_TMA.png")))
        self.assertEqual(set(boxes.idx), {0})
        self.assertEqual(len(plt.gcf().axes), 1)
        png, boxes = self._draw(map_slides=["TMA10"])
        self.assertEqual(os.path.basename(png), "run_region_maps_TMA10.png")
        self.assertEqual(set(boxes.idx), {1})

    def test_map_slides_unknown(self):
        with self.assertRaisesRegex(ValueError, "TMA6"):
            self._draw(map_slides=["TMA6"])

    def test_show_false_closes(self):
        ex.plot_region_box_map(FILES, self.images, self.frames, {0: (0.1, 0.2), 1: (0.1, 0.2)}, self.out,
                               "m.png", show=False)
        self.assertEqual(plt.get_fignums(), [])
        self.assertTrue(os.path.exists(os.path.join(self.out, "m.png")))

    def test_stretch(self):
        im = np.linspace(0, 1, 1001)
        s = ex.stretch(im)
        self.assertEqual(s.min(), 0.0)
        self.assertEqual(s.max(), 1.0)
        # every pixel recorded (zeros included in the percentiles; by default exact zeros are left out)
        mid = ex.stretch(np.array([0.0] * 10 + [0.25] + [1.0] * 10), recorded=np.ones(21, bool))
        self.assertAlmostEqual(mid[10], 0.5)                  # gamma 0.5: 0.25 -> 0.5


class RegionMap(unittest.TestCase):
    """write_region_map (after cropping): the colour of each box and the legend in the header."""

    CYAN, AMBER, RED = (0, 220, 255), (255, 180, 0), (255, 60, 60)

    def test_colours_and_legend(self):
        # 1-3 plain, 4 large only, 5 and 6 overlap, 7 multi_part, 8 large and multi_part
        rows = [(1, 20, 20, 100, 100, 1), (2, 220, 20, 100, 100, 1), (3, 420, 20, 100, 100, 1),
                (4, 20, 220, 200, 200, 1), (5, 420, 220, 100, 100, 1), (6, 500, 300, 100, 100, 1),
                (7, 620, 20, 100, 100, 2), (8, 20, 500, 200, 200, 2)]
        boxes = ex.flag_boxes(pd.DataFrame(rows, columns=["region_id", "x", "y", "w", "h", "n_parts"]))
        self.assertEqual(boxes["flags"].tolist(),
                         ["", "", "", "large", "overlap:6", "overlap:5", "multi_part", "large multi_part"])
        with tempfile.TemporaryDirectory() as out:
            qptiff = os.path.join(out, "s.qptiff")
            tifffile.imwrite(qptiff, np.random.default_rng(0).integers(1, 50, (2, 800, 800), dtype=np.uint16))
            with tifffile.TiffFile(qptiff) as tif, \
                    mock.patch.object(ex, "_draw_regions", wraps=ex._draw_regions) as draw:
                _, png = ex.write_region_map(tif, boxes, "s", out)
            rgb = np.asarray(Image.open(png).convert("RGB"))
        header = draw.call_args.args[4]
        for text in ("8 regions, 5 flagged",
                     "overlap (2, red) = crop box overlaps another selected box",
                     "multi_part (2, red) = more than one tissue piece (>= 5%) in the region",
                     "large (2, amber; red with another flag) = w, h or area > 1.5 x the slide's median box"):
            self.assertIn(text, header)
        top = rgb.shape[0] - 800                                  # the header above the slide (overview at 1x)
        want = [self.CYAN] * 3 + [self.AMBER] + [self.RED] * 4
        for (rid, x, y, w, h, _), col in zip(rows, want):
            self.assertEqual(tuple(rgb[top + y + h // 2, x]), col, f"region {rid}")


class DetectTissueROIs(unittest.TestCase):
    """detect_tissue_ROIs writes the box map next to the coloured map (spacec's label_tissue on a synthetic image)."""

    @classmethod
    def setUpClass(cls):
        import contextlib
        import io
        cls.boot = tempfile.TemporaryDirectory()
        b = cls.boot.name
        with open(os.path.join(b, "settings.yaml"), "w") as f:
            f.write("project: {}\n")
        with open(os.path.join(b, "config.yaml"), "w") as f:
            f.write(f"root_path: {b}/root\ndata_path: {b}/data\n")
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
        cls.boot.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        im = np.zeros((60, 80))
        im[5:21, 10:16] = 1.0          # punch, lower-left on the slide: second by y_then_x
        im[2:10, 50:70] = 1.0          # punch, top right: first
        self.images = {os.path.basename(FILES[0]): im}
        self.cut = pd.DataFrame({"idx": [0], "lower_cutoff": [0.2], "upper_cutoff": [0.8]})

    def tearDown(self):
        plt.close("all")
        self.tmp.cleanup()

    def test_box_map_written(self):
        frames, summary = self.utils.detect_tissue_ROIs(
            FILES[:1], self.images, self.tmp.name, self.cut, output_filename="p_region_numbers_all_TMA.png",
            box_map_filename="p_region_maps_all_TMA.png")
        files = sorted(os.listdir(self.tmp.name))
        self.assertEqual(files, ["p_region_maps_all_TMA.png", "p_region_numbers_all_TMA.png"])
        _, boxes = ex.plot_region_box_map(FILES[:1], self.images, frames, summary, self.tmp.name, "x.png",
                                          show=False)
        got = {r.region: (r.x0, r.x1, r.y0, r.y1) for r in boxes.itertuples()}
        self.assertEqual(got, {1: (50, 69, 2, 9), 2: (10, 15, 5, 20)})
        self.assertEqual(sorted(frames[0]["region1"].unique()), [1, 2])

    def test_box_map_off(self):
        self.utils.detect_tissue_ROIs(FILES[:1], self.images, self.tmp.name, self.cut,
                                      output_filename="n.png", box_map=False)
        self.assertEqual(os.listdir(self.tmp.name), ["n.png"])

    def test_map_slides(self):
        self.utils.detect_tissue_ROIs(FILES[:1], self.images, self.tmp.name, self.cut, output_filename="n.png",
                                      box_map_filename="region_maps_all_TMA.png", map_slides=["TMA1"])
        self.assertEqual(sorted(os.listdir(self.tmp.name)), ["n.png", "region_maps_TMA1.png"])


if __name__ == "__main__":
    unittest.main()
