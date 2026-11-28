"""Unit tests for phenalizer.background (stdlib unittest).

    PYTHONPATH=. python -m unittest tests.test_background -v
"""
import json
import os
import tempfile
import unittest

import numpy as np
import shapely
from shapely.geometry import shape

from phenalizer import background as bg


def rasterise(geom, shp, ds=1):
    """Mask pixel j is set when the centre of its full-res block lies in geom."""
    yy, xx = np.mgrid[0:shp[0], 0:shp[1]]
    pts = shapely.points((xx.ravel() + 0.5) * ds, (yy.ravel() + 0.5) * ds)
    return shapely.contains(geom, pts).reshape(shp)


class TestPolygons(unittest.TestCase):
    def check(self, m, ds=1):
        g = bg.mask_to_polygons(m, ds=ds)
        back = rasterise(g, m.shape, ds)
        self.assertEqual(int((back != m).sum()), 0)
        return g

    def test_square_with_hole_and_island(self):
        m = np.zeros((60, 60), bool)
        m[5:55, 5:55] = True
        m[15:45, 15:45] = False          # hole
        m[25:35, 25:35] = True           # island in the hole
        g = self.check(m)
        self.assertAlmostEqual(g.area, m.sum(), delta=0.02 * m.sum())

    def test_downsampled_coordinates(self):
        m = np.zeros((20, 30), bool)
        m[2:6, 3:10] = True
        g = self.check(m, ds=2)
        self.assertEqual(tuple(round(v) for v in g.bounds), (6, 4, 20, 12))

    def test_random_blobs_and_diagonal_pinches(self):
        rng = np.random.default_rng(3)
        m = rng.random((80, 90)) < 0.45
        self.check(m)

    def test_empty(self):
        self.assertTrue(bg.mask_to_polygons(np.zeros((5, 5), bool)).is_empty)


class TestMask(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        self.shp = (300, 300)
        stack = rng.normal(100, 5, (4,) + self.shp).astype(np.float32)          # glass: 100 +- 5
        yy, xx = np.mgrid[0:300, 0:300]
        self.tissue = (xx > 150)                                                  # right half tissue
        stack[:, self.tissue] += 200
        self.air = (np.hypot(xx - 225, yy - 150) < 20)                            # an air space in the tissue
        stack[:, self.air] -= 200
        self.cells = np.zeros(self.shp, bool)
        for y in range(10, 300, 12):
            for x in range(158, 300, 12):
                if not self.air[y, x] and np.hypot(x - 225, y - 150) > 26:
                    self.cells[max(0, y - 2):y + 3, x - 2:x + 3] = True
        self.stack = stack

    def test_glass_and_air_are_background_cells_are_not(self):
        m, info = bg.background_mask(self.stack, self.cells, px_um=1.0)
        self.assertGreater(m[:, :140].mean(), 0.95)                               # glass
        self.assertGreater(m[self.air].mean(), 0.5)                               # the air space (minus the margin)
        self.assertFalse(m[self.cells].any())
        self.assertLess(m[:, 160:][~self.air[:, 160:]].mean(), 0.01)              # tissue
        self.assertEqual(info["score"], "max")

    def test_cell_margin(self):
        from scipy import ndimage as ndi
        m, _ = bg.background_mask(self.stack, self.cells, px_um=1.0, cell_um=4.0)
        d = ndi.distance_transform_edt(~self.cells)
        self.assertTrue((d[m] > 4.0).all())

    def test_one_bright_channel_keeps_tissue(self):
        st = self.stack.copy()
        st[:, self.tissue] -= 200                                                 # tissue dark in all channels ...
        st[2, self.tissue] += 200                                                 # ... except one
        m, _ = bg.background_mask(st, self.cells, px_um=1.0)
        self.assertLess(m[:, 160:].mean(), 0.05)

    def test_threshold_robust_to_anucleate_tissue(self):
        st = self.stack.copy()
        st[:, 20:80, 20:120] += 200                                               # bright, no cells (e.g. red cells)
        m, info = bg.background_mask(st, self.cells, px_um=1.0)
        self.assertLess(info["threshold"], 15)                                    # a q99 would jump to tissue level
        self.assertLess(m[25:75, 25:115].mean(), 0.05)                            # the bright patch stays tissue
        self.assertGreater(m[150:, :60].mean(), 0.95)                             # the glass is still background

    def test_no_glass_raises(self):
        with self.assertRaises(ValueError):
            bg.background_mask(self.stack, np.ones(self.shp, bool), px_um=1.0)

    def test_geojson(self):
        m, _ = bg.background_mask(self.stack, self.cells, px_um=1.0)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "S_reg001.background.geojson")
            bg.write_geojson(p, bg.mask_to_polygons(m), properties={"unique_region": "S_reg001"})
            with open(p) as fh:
                fc = json.load(fh)
            f = fc["features"][0]
            self.assertEqual(f["properties"]["classification"]["names"], ["background", "auto"])
            self.assertEqual(f["properties"]["class"], "background:auto")
            self.assertGreater(shape(f["geometry"]).area, 0.9 * m.sum())



class TestHierarchy(unittest.TestCase):
    def setUp(self):
        self.m = np.zeros((100, 100), bool)
        self.m[:, :10] = True                      # glass at the left border
        self.m[40:60, 40:60] = True                # dim patch inside the tissue
        self.m[70:90, 70:90] = True                # air space inside the tissue

    def test_areas_win(self):
        m, info = bg.apply_hierarchy(self.m, areas=[shapely.box(65, 65, 95, 95)])
        self.assertFalse(m[70:90, 70:90].any())
        self.assertEqual(info["removed_by_areas_px"], 400)
        self.assertTrue(m[40:60, 40:60].all())

    def test_tear_pieces_inside_dropped_border_kept(self):
        from shapely.geometry import LineString
        tear = LineString([(0, 50), (55, 50)])     # from the glass into the dim patch
        m, info = bg.apply_hierarchy(self.m, tears=[tear])
        self.assertFalse(m[40:60, 40:60].any())
        self.assertTrue(m[:, :10].all())           # glass touches the border: kept
        self.assertTrue(m[70:90, 70:90].all())
        self.assertEqual(info["removed_tear_pieces"], 1)

    def test_downsampled(self):
        g = shapely.box(80, 80, 120, 120)          # full-res, ds 2 -> pixels 40..59
        self.assertEqual(int(bg.rasterise([g], (100, 100), ds=2).sum()), 400)


if __name__ == "__main__":
    unittest.main()
