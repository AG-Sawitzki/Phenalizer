"""Unit tests for phenalizer.separation (stdlib unittest).

    PYTHONPATH=. python -m unittest tests.test_separation -v
"""
import unittest

import numpy as np

from phenalizer import separation as sep


class TestMixture(unittest.TestCase):
    def test_recovers_two_components(self):
        rng = np.random.default_rng(1)
        v = np.concatenate([rng.normal(0, 1, 9000), rng.normal(6, 1.5, 1000)])
        f = sep.gmm2(v)
        self.assertAlmostEqual(f["mu_neg"], 0, delta=0.1)
        self.assertAlmostEqual(f["mu_pos"], 6, delta=0.2)
        self.assertAlmostEqual(f["w_pos"], 0.1, delta=0.02)
        d = sep.ashman_d(f)
        self.assertAlmostEqual(d, np.sqrt(2) * 6 / np.sqrt(1 + 1.5 ** 2), delta=0.3)
        t = sep.gmm_threshold(f)
        self.assertTrue(2 < t < 4.5)

    def test_small_positive_component(self):
        rng = np.random.default_rng(2)
        v = np.concatenate([rng.normal(0, 1, 19700), rng.normal(8, 1, 300)])
        f = sep.gmm2(v)
        self.assertAlmostEqual(f["w_pos"], 0.015, delta=0.005)
        self.assertGreater(sep.ashman_d(f), 5)

    def test_bimodality_coefficient(self):
        rng = np.random.default_rng(3)
        self.assertAlmostEqual(sep.bimodality_coefficient(rng.normal(0, 1, 200000)), 1 / 3, delta=0.02)
        v = np.concatenate([rng.normal(0, 1, 50000), rng.normal(6, 1, 50000)])
        self.assertGreater(sep.bimodality_coefficient(v), 5 / 9)

    def test_valley(self):
        rng = np.random.default_rng(4)
        uni = rng.normal(0, 1, 50000)
        self.assertLess(sep.valley_depth(uni, sep.gmm_threshold(sep.gmm2(uni))), 0.15)
        bi = np.concatenate([rng.normal(0, 1, 30000), rng.normal(8, 1, 20000)])
        self.assertGreater(sep.valley_depth(bi, sep.gmm_threshold(sep.gmm2(bi))), 0.9)

    def test_glass_units(self):
        rng = np.random.default_rng(5)
        glass = rng.normal(1, 0.1, 10000)
        v = np.concatenate([rng.normal(1.2, 0.1, 9000), rng.normal(3, 0.2, 1000)])
        m = sep.separation_measures(v, glass)
        self.assertAlmostEqual(m["pos_median_gu"], 20, delta=1.5)
        self.assertAlmostEqual(m["neg_median_gu"], 2, delta=0.5)

    def test_zero_spike_and_tiny_component(self):
        rng = np.random.default_rng(6)
        v = np.concatenate([np.zeros(300), rng.normal(3, 0.5, 100000)])
        m = sep.separation_measures(v)
        self.assertAlmostEqual(m["zero_share"], 300 / 100300)
        self.assertGreater(m["mu_neg"], 1)                    # the zeros are not a component
        t = np.concatenate([rng.normal(3, 0.5, 100000), rng.normal(8, 0.3, 200)])
        self.assertTrue(sep.separation_measures(t)["degenerate"])
        b = np.concatenate([rng.normal(0, 1, 50000), rng.normal(6, 1, 50000)])
        self.assertFalse(sep.separation_measures(b)["degenerate"])

    def test_degenerate(self):
        m = sep.separation_measures(np.ones(1000))
        self.assertTrue(np.isnan(m["ashman_d"]))
        self.assertEqual(m["n"], 1000)


class TestCells(unittest.TestCase):
    def setUp(self):
        lab = np.zeros((40, 60), np.int32)
        lab[5:25, 5:25] = 3          # 20 x 20
        lab[5:25, 25:45] = 7         # touches cell 3
        lab[30:33, 50:53] = 9        # 3 x 3, far
        self.lab = lab
        rng = np.random.default_rng(0)
        self.img = rng.integers(0, 1000, lab.shape).astype(np.uint16)
        self.g = sep.CellGeometry(lab)

    def brute_depth(self):
        from scipy import ndimage as ndi
        pad = np.pad(self.lab, 1)
        c = pad[1:-1, 1:-1]
        edge = (c > 0) & ((pad[:-2, 1:-1] != c) | (pad[2:, 1:-1] != c) | (pad[1:-1, :-2] != c) | (pad[1:-1, 2:] != c))
        return ndi.distance_transform_edt((c > 0) & ~edge)

    def test_geometry(self):
        g = self.g
        self.assertEqual(list(g.labels), [3, 7, 9])
        self.assertEqual(list(g.area_px), [400, 400, 9])
        self.assertAlmostEqual(g.y[0], 14.5)
        self.assertAlmostEqual(g.x[1], 34.5)

    def test_variants_match_brute_force(self):
        f = self.g.features(self.img)
        d = self.brute_depth()
        for i, l in enumerate([3, 7, 9]):
            m = self.lab == l
            v = self.img[m].astype(float)
            dd = d[m]
            self.assertAlmostEqual(f["mean"][i], v.mean())
            self.assertAlmostEqual(f["median"][i], np.median(v))
            self.assertAlmostEqual(f["p90"][i], np.quantile(v, 0.9))
            self.assertAlmostEqual(f["ring"][i], v[dd < 2].mean())
            self.assertAlmostEqual(f["core"][i], v[dd >= 0.5 * dd.max()].mean())
            self.assertAlmostEqual(f["erode1"][i], v[dd >= 1].mean())
            if (dd >= 2).any():
                self.assertAlmostEqual(f["erode2"][i], v[dd >= 2].mean())
            else:
                self.assertTrue(np.isnan(f["erode2"][i]))
        self.assertTrue(np.isnan(f["erode2"][2]))          # 3 x 3 cell: nothing left after 2 px

    def test_float_image(self):
        img = self.img.astype(np.float32) / 7
        f = self.g.features(img, variants=("median",))
        self.assertAlmostEqual(f["median"][0], float(np.median(img[self.lab == 3])), places=4)

    def test_membrane_vs_nuclear(self):
        img = np.zeros(self.lab.shape, np.uint16)
        d = self.brute_depth()
        img[(self.lab == 3) & (d < 2)] = 1000             # membrane marker on cell 3
        img[(self.lab == 7) & (d >= 5)] = 1000            # nuclear marker on cell 7
        f = self.g.features(img)
        self.assertGreater(f["ring"][0], f["mean"][0])
        self.assertEqual(f["core"][0], 0)
        self.assertGreater(f["core"][1], f["mean"][1])
        self.assertEqual(f["ring"][1], 0)

    def test_touching(self):
        self.assertEqual(self.g.touching(self.lab).tolist(), [[0, 1]])


class TestPairsAndSpill(unittest.TestCase):
    def test_pair_stats(self):
        # chain 0-1-2-3-4; 0 A+, 1 DP, 2 B+, 3 none, 4 DP alone
        a = np.array([1, 1, 0, 0, 1], bool)
        b = np.array([0, 1, 1, 0, 1], bool)
        e = np.array([[0, 1], [1, 2], [2, 3]])
        s = sep.pair_stats(a, b, e)
        self.assertEqual((s["n_a"], s["n_b"], s["n_dp"]), (3, 3, 2))
        self.assertEqual(s["n_dp_contact"], 1)
        self.assertAlmostEqual(s["dp_contact_share"], 0.5)
        self.assertAlmostEqual(s["spa_touch_spb"], 0.0)
        self.assertAlmostEqual(s["dp_touch_spb"], 0.5)                # cell 1 touches B-only cell 2
        self.assertAlmostEqual(s["dp_touch_spa"], 0.5)                # cell 1 touches A-only cell 0
        self.assertAlmostEqual(s["dp_expected"], 9 / 5)

    def test_spill_in(self):
        v = np.array([10, 3, 1, 1, 10, 3], float)
        pos = v > 5
        adj = np.array([[0, 1], [4, 5]])
        s = sep.spill_in(v, pos, adj)
        self.assertEqual((s["n_neg_touch"], s["n_neg_free"]), (2, 2))
        self.assertAlmostEqual(s["spill_diff"], 2.0)
        self.assertAlmostEqual(s["spill_index"], 2.0 / (10 - 2))

    def test_spill_ring_core(self):
        v = np.array([10, 3, 1, 1, 10, 3], float)
        ring = np.array([10, 5, 1, 1, 10, 5], float)
        core = np.array([10, 1, 1, 1, 10, 1], float)
        s = sep.spill_in(v, v > 5, np.array([[0, 1], [4, 5]]), ring, core)
        self.assertAlmostEqual(s["ring_core_diff"], 4.0)

    def test_touches(self):
        t = sep.touches(np.array([[0, 1], [2, 3]]), np.array([False, False, True, False]))
        self.assertEqual(t.tolist(), [False, False, False, True])


class TestPartial(unittest.TestCase):
    def test_common_factor_removed(self):
        rng = np.random.default_rng(7)
        n = 40000
        f = rng.normal(0, 1, n)                                    # shared density / thickness
        a = rng.random(n) < 0.3                                    # lineage A ...
        b = ~a & (rng.random(n) < 0.4)                             # ... and B, exclusive
        x = f + 2 * a + rng.normal(0, 0.5, n)
        y = f + 2 * b + rng.normal(0, 0.5, n)
        others = f[:, None] + rng.normal(0, 0.5, (n, 10))
        Z = sep.robust_z(np.column_stack([x, y, others]))
        cf = sep.common_factor(Z, exclude=(0, 1))
        rho, part, _, _ = sep.partial_spearman(x, y, cf)
        self.assertGreater(rho, 0.2)                               # raw: the shared factor wins
        self.assertLess(part, -0.2)                                # partial: exclusive lineages anti-correlated

    def test_factor_residual_recovers_lineage(self):
        rng = np.random.default_rng(9)
        n = 60000
        f = rng.normal(0, 1, n)
        a = rng.random(n) < 0.2
        x = 1.5 * f + 2 * a + rng.normal(0, 0.4, n)                # lineage hidden under a strong shared factor
        cf = np.median(f[:, None] + rng.normal(0, 0.3, (n, 15)), axis=1)
        raw = sep.separation_measures(x)
        res = sep.separation_measures(sep.factor_residual(x, cf))
        self.assertGreater(res["ashman_d"], raw["ashman_d"] + 1)
        self.assertAlmostEqual(res["w_pos"], 0.2, delta=0.05)

    def test_nested_stays_positive(self):
        rng = np.random.default_rng(8)
        n = 40000
        f = rng.normal(0, 1, n)
        a = rng.random(n) < 0.4
        sub = a & (rng.random(n) < 0.5)
        x = f + 2 * sub + rng.normal(0, 0.5, n)
        y = f + 2 * a + rng.normal(0, 0.5, n)
        cf = np.median(f[:, None] + rng.normal(0, 0.5, (n, 10)), axis=1)
        self.assertGreater(sep.partial_spearman(x, y, cf)[1], 0.2)

    def test_floor_factor_ignores_a_dominant_lineage(self):
        rng = np.random.default_rng(10)
        n = 20000
        f = rng.normal(0, 1, n)
        epi = rng.random(n) < 0.5
        Z = f[:, None] + rng.normal(0, 0.3, (n, 12))
        Z[:, :6] += 3 * epi[:, None]                               # half of the panel is one lineage
        med = sep.common_factor(Z)
        floor = sep.common_factor(Z, q=0.25)
        self.assertGreater(np.median(med[epi]) - np.median(med[~epi]), 1.0)     # median: the lineage enters
        self.assertLess(np.median(floor[epi]) - np.median(floor[~epi]), 0.5)    # floor: mostly not
        self.assertGreater(np.corrcoef(floor, f)[0, 1], 0.8)

    def test_row_nanquantile(self):
        rng = np.random.default_rng(11)
        M = rng.normal(size=(500, 9))
        M[rng.random(M.shape) < 0.2] = np.nan
        M[3] = np.nan
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ref = np.nanquantile(M, 0.25, axis=1)
        np.testing.assert_allclose(sep._row_nanquantile(M, 0.25), ref, equal_nan=True)

    def test_lineage_exclude(self):
        names = ["DAPI", "CD3", "CD4", "CD19", "CD45", "Epcam", "Ki67"]
        lin = {"CD3": {"immune", "T"}, "CD4": {"immune", "T"}, "CD19": {"immune", "B"}, "CD45": {"immune"},
               "Epcam": {"epithelial"}}
        self.assertEqual(sep.lineage_exclude(names, lin, ("CD3", "CD19")), (1, 2, 3, 4))
        self.assertEqual(sep.lineage_exclude(names, lin, ("CD45", "Epcam")), (1, 2, 3, 4, 5))
        self.assertEqual(sep.lineage_exclude(names, {}, ("DAPI", "Ki67")), (0, 6))


class TestMaskQuality(unittest.TestCase):
    def test_numbers(self):
        q = sep.mask_quality(np.array([40, 100, 400, 2000]), px_um=0.5, dapi_p90=np.array([1, 3, 3, 3.0]),
                             dapi_threshold=2.0)
        self.assertEqual(q["n_cells"], 4)
        self.assertAlmostEqual(q["share_small"], 0.25)         # 10 µm²
        self.assertAlmostEqual(q["share_large"], 0.25)         # 500 µm²
        self.assertAlmostEqual(q["share_no_dapi_core"], 0.25)


if __name__ == "__main__":
    unittest.main()
