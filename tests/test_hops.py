"""Unit tests for phenalizer.hops (synthetic cells; stdlib unittest).

    PYTHONPATH=. python -m unittest tests.test_hops -v
"""
import os
import tempfile
import unittest

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import LineString, Point

from phenalizer import hops

N_RING = 40
R_RING = 100.0
R_LUMEN = 80.0


def ring(n=N_RING, r=R_RING, center=True):
    a = 2 * np.pi * np.arange(n) / n
    x, y = 500 + r * np.cos(a), 500 + r * np.sin(a)
    if center:
        x, y = np.append(x, 500.0), np.append(y, 500.0)
    return x, y


def polys(lumens=(), tears=(), region="R"):
    rows = [{"unique_region": region, "layer": "architecture", "label": "lumen", "geometry": g} for g in lumens]
    rows += [{"unique_region": region, "layer": "integrity", "label": "tear", "geometry": g} for g in tears]
    return pd.DataFrame(rows, columns=["unique_region", "layer", "label", "geometry"])


def obs_of(x, y, region="R", piece=None):
    # obs x, y in pixel-index convention: compute_hops adds 0.5
    o = pd.DataFrame({"unique_region": region, "x": np.asarray(x) - 0.5, "y": np.asarray(y) - 0.5},
                     index=[f"c{i}" for i in range(len(x))])
    if piece is not None:
        o["ann_integrity_piece"] = piece
    return o


class TestRing(unittest.TestCase):
    """40 cells on a circle (r 100) around a round lumen (r 80), one cell in the middle."""

    def setUp(self):
        self.x, self.y = ring()
        self.lumen = Point(500, 500).buffer(R_LUMEN, quad_segs=64)

    def hop_between(self, a, b, lumens):
        t = np.zeros(len(self.x), bool)
        t[a] = True
        cols, edges, rep = hops.compute_hops(obs_of(self.x, self.y), polys(lumens), {"t": t})
        return int(cols["hops_to_t"].iloc[b]), edges, rep

    def test_with_lumen_walks_around(self):
        h, edges, rep = self.hop_between(0, N_RING // 2, [self.lumen])
        self.assertEqual(h, N_RING // 2)                     # half the ring, not 1
        r = rep["per_region"][0]
        self.assertGreater(r["n_cut_lumen"], 0)
        self.assertEqual(r["n_isolated_cells"], 1)           # the middle cell sits in the lumen

    def test_middle_cell_unreachable_is_minus_one(self):
        t = np.zeros(len(self.x), bool)
        t[0] = True
        cols, _, rep = hops.compute_hops(obs_of(self.x, self.y), polys([self.lumen]), {"t": t})
        self.assertEqual(cols["hops_to_t"].dtype, np.int64)
        self.assertEqual(int(cols["hops_to_t"].iloc[-1]), -1)
        self.assertEqual(rep["per_region"][0]["n_unreachable_t"], 1)
        self.assertFalse(cols["hops_to_t"].isna().any())

    def test_without_lumen_short(self):
        h, _, rep = self.hop_between(0, N_RING // 2, [])
        self.assertIn(h, (1, 2))
        self.assertEqual(rep["per_region"][0]["n_cut_lumen"], 0)

    def test_touching_the_lumen_edge_is_not_a_cut(self):
        # a lumen far away, and one that only touches the edge 0-1 from outside: nothing is cut
        small = Point(500, 500).buffer(10)
        x = np.array([0.0, 100.0, 50.0])
        y = np.array([0.0, 0.0, 50.0])
        tangent = Point(50, -10).buffer(10)                   # touches the edge 0-1 at (50, 0)
        e, _, reason = hops.region_graph(x, y, [small, tangent])
        self.assertTrue((reason == "").all())

    def test_hops_along_ring_increase(self):
        t = np.zeros(len(self.x), bool)
        t[0] = True
        cols, _, _ = hops.compute_hops(obs_of(self.x, self.y), polys([self.lumen]), {"t": t})
        h = cols["hops_to_t"].to_numpy()[:N_RING]
        expect = np.minimum(np.arange(N_RING), N_RING - np.arange(N_RING))
        np.testing.assert_array_equal(h, expect)


class TestCuts(unittest.TestCase):
    def grid(self):
        xs, ys = np.meshgrid(np.arange(0, 100, 10.0), np.arange(0, 50, 10.0))
        return xs.ravel() + 0.25 * (ys.ravel() % 20 == 0), ys.ravel()   # tiny shift: unique triangulation

    def test_tear_kept_by_default_cut_on_request(self):
        x, y = self.grid()
        tear = LineString([(45, -10), (45, 60)])
        t = x < 40
        cols, _, rep = hops.compute_hops(obs_of(x, y), polys(tears=[tear]), {"left": t})
        self.assertEqual(rep["per_region"][0]["n_cut_tear"], 0)
        self.assertTrue((cols["hops_to_left"] >= 0).all())
        cols2, edges2, rep2 = hops.compute_hops(obs_of(x, y), polys(tears=[tear]), {"left": t}, cut_tears=True)
        self.assertGreater(rep2["per_region"][0]["n_cut_tear"], 0)
        right = x > 45
        self.assertTrue((cols2["hops_to_left"].to_numpy()[right] == -1).all())
        self.assertEqual(set(edges2.loc[edges2.cut, "reason"]), {"tear"})

    def test_max_edge_length(self):
        x = np.array([0.0, 10, 20, 200, 210])
        y = np.array([0.0, 5, 0, 0, 5])
        e, length, reason = hops.region_graph(x, y, max_edge_px=50)
        self.assertTrue(((length > 50) == (reason == "length")).all())
        e0, _, reason0 = hops.region_graph(x, y)
        self.assertTrue((reason0 == "").all())               # off by default

    def test_lumen_wins_over_length(self):
        x = np.array([0.0, 100.0, 50.0])
        y = np.array([0.0, 0.0, 80.0])
        lumen = Point(50, 0).buffer(5)                       # on edge 0-1
        e, _, reason = hops.region_graph(x, y, [lumen], max_edge_px=60)
        r = dict(zip(map(tuple, e), reason))
        self.assertEqual(r[(0, 1)], "lumen")


class TestTargetsAndDistances(unittest.TestCase):
    def test_lining_cells(self):
        x, y = ring(center=True)
        lumen = Point(500, 500).buffer(R_LUMEN)
        lin = hops.lining_cells(x, y, [lumen], within_px=25)
        self.assertTrue(lin[:N_RING].all())                  # ring at 20 px from the edge
        self.assertFalse(lin[-1])                            # middle: 80 px from the edge
        self.assertFalse(hops.lining_cells(x, y, [lumen], within_px=15)[:N_RING].any())

    def test_marker_positive(self):
        self.assertEqual(hops.marker_positive([0.5, 2.0, np.nan, 3.0], 1.0).tolist(), [False, True, False, True])

    def test_euclidean_only_within_piece(self):
        x = np.array([0.0, 10, 20, 100, 110])
        y = np.zeros(5)
        piece = ["piece_01", "piece_01", "piece_01", "piece_02", None]
        t = np.array([True, False, False, False, False])
        d = hops.euclidean_within_piece(x, y, t, piece)
        np.testing.assert_allclose(d[:3], [0, 10, 20])
        self.assertTrue(np.isnan(d[3]) and np.isnan(d[4]))   # other piece / no piece

    def test_no_target_in_region(self):
        x, y = ring()
        cols, _, rep = hops.compute_hops(obs_of(x, y), polys(), {"t": np.zeros(len(x), bool)})
        self.assertTrue((cols["hops_to_t"] == -1).all())
        self.assertTrue(cols["dist_to_t_px"].isna().all())
        self.assertEqual(rep["per_region"][0]["n_targets_t"], 0)

    def test_regions_are_separate(self):
        x, y = ring(center=False)
        o = pd.concat([obs_of(x, y, "A"), obs_of(x, y, "B")])
        o.index = [f"c{i}" for i in range(len(o))]
        t = np.zeros(len(o), bool)
        t[0] = True                                          # a target only in A
        cols, edges, rep = hops.compute_hops(o, polys(), {"t": t})
        self.assertTrue((cols["hops_to_t"].to_numpy()[N_RING:] == -1).all())
        self.assertTrue((cols["hops_to_t"].to_numpy()[:N_RING] >= 0).all())
        self.assertEqual(set(edges.unique_region), {"A", "B"})
        self.assertFalse(((edges.i < N_RING) & (edges.j >= N_RING)).any())

    def test_piece_column_missing_warns(self):
        x, y = ring()
        _, _, rep = hops.compute_hops(obs_of(x, y), polys(), {"t": np.arange(len(x)) == 0})
        self.assertTrue(any("one piece" in w for w in rep["warnings"]))

    def test_qc_figure(self):
        x, y = ring()
        lumen = Point(500, 500).buffer(R_LUMEN)
        t = np.arange(len(x)) == 0
        o = obs_of(x, y)
        cols, edges, _ = hops.compute_hops(o, polys([lumen]), {"t": t})
        with tempfile.TemporaryDirectory() as d:
            out = hops.qc_figure("R", o, cols, edges, polys([lumen]), "t", os.path.join(d, "q.png"))
            self.assertGreater(os.path.getsize(out), 10000)



class TestBackground(unittest.TestCase):
    """Two rows of cells (y = 0 and y = 30) with a gap between them, 10 cells each (x = 0, 10, ..., 90).
    The background covers the gap; it cuts the cross edges unless they cross a tear or the gap lies in
    another area annotation."""

    BG = ("background", "auto")

    def setUp(self):
        xs = np.arange(10) * 10.0
        self.x = np.concatenate([xs, xs])
        self.y = np.concatenate([np.zeros(10), np.full(10, 30.0)])
        self.gap = shapely.box(-20, 8, 110, 22)

    def table(self, extra=()):
        rows = [{"unique_region": "R", "layer": "background", "label": "auto", "geometry": self.gap}]
        rows += [dict(unique_region="R", **e) for e in extra]
        return pd.DataFrame(rows)

    def cross_cut(self, p):
        lumens, bg = hops.region_cut_areas(p, "R", [self.BG, ("architecture", "lumen")])
        tears = list(p.loc[p.layer == "integrity", "geometry"])
        e, _, reason = hops.region_graph(self.x, self.y, lumens, tears, background=bg)
        cross = (e[:, 0] < 10) != (e[:, 1] < 10)
        return e, reason, cross

    def test_background_cuts_the_gap(self):
        e, reason, cross = self.cross_cut(self.table())
        self.assertTrue((reason[cross] == "background").all())
        self.assertTrue((reason[~cross] == "").all())

    def test_not_across_a_tear(self):
        tear = LineString([(-20, 15), (45, 15)])                        # tear along the left half of the gap
        e, reason, cross = self.cross_cut(self.table([{"layer": "integrity", "label": "tear", "geometry": tear}]))
        left = cross & (np.maximum(self.x[e[:, 0]], self.x[e[:, 1]]) < 40)
        right = cross & (np.minimum(self.x[e[:, 0]], self.x[e[:, 1]]) > 50)
        self.assertTrue(left.any() and right.any())
        self.assertTrue((reason[left] == "").all())                     # across the tear: kept
        self.assertTrue((reason[right] == "background").all())          # no tear there: cut

    def test_lowest_in_the_hierarchy(self):
        tissue = shapely.box(-20, -5, 45, 35)                           # left half drawn as tissue (not a cut class)
        e, reason, cross = self.cross_cut(self.table([{"layer": "architecture", "label": "mucosa", "geometry": tissue}]))
        left = cross & (np.maximum(self.x[e[:, 0]], self.x[e[:, 1]]) < 40)
        self.assertTrue((reason[left] == "").all())
        self.assertTrue((reason[cross & ~left & (np.minimum(self.x[e[:, 0]], self.x[e[:, 1]]) > 50)] == "background").all())

    def test_drawn_lumen_still_cuts_across_tears(self):
        tear = LineString([(-20, 15), (110, 15)])
        lumen = shapely.box(-20, 8, 110, 22)
        p = pd.DataFrame([{"unique_region": "R", "layer": "architecture", "label": "lumen", "geometry": lumen},
                          {"unique_region": "R", "layer": "integrity", "label": "tear", "geometry": tear}])
        e, reason, cross = self.cross_cut(p)
        self.assertTrue((reason[cross] == "lumen").all())

    def test_compute_hops_reports(self):
        o = obs_of(self.x, self.y)
        t = np.zeros(20, bool); t[0] = True
        _, _, rep = hops.compute_hops(o, self.table(), {"t": t}, cut_classes=[self.BG])
        r = rep["per_region"][0]
        self.assertEqual(r["n_background_areas"], 1)
        self.assertGreater(r["n_cut_background"], 0)
        self.assertEqual(r["n_cut_lumen"], 0)


if __name__ == "__main__":
    unittest.main()


class TestTypePairs(unittest.TestCase):
    """Cells on a line (the graph is a chain): A A B A B B C."""

    def setUp(self):
        self.x = np.arange(7) * 10.0
        self.y = np.zeros(7)
        self.lab = np.array(["A", "A", "B", "A", "B", "B", "C"], dtype=object)
        self.e, _, r = hops.region_graph(self.x, self.y)
        self.keep = r == ""

    def table(self, **kw):
        return hops.type_pair_hops(7, self.e, self.keep, self.lab, **kw).set_index(["type_a", "type_b"])

    def test_chain_is_a_chain(self):
        self.assertEqual(sorted(map(tuple, self.e)), [(i, i + 1) for i in range(6)])

    def test_a_to_b(self):
        t = self.table()
        # A cells at 0, 1, 3: nearest B at 2 -> 2, 1, 1 hops
        self.assertEqual(t.loc[("A", "B"), "median_hops"], 1.0)
        self.assertAlmostEqual(t.loc[("A", "B"), "mean_hops"], 4 / 3)
        # B cells at 2, 4, 5: nearest A 1, 1, 2
        self.assertAlmostEqual(t.loc[("B", "A"), "mean_hops"], 4 / 3)
        self.assertEqual(t.loc[("A", "C"), "median_hops"], 5.0)          # 6, 5, 3 hops

    def test_same_type_excludes_itself(self):
        t = self.table()
        # B at 2, 4, 5: nearest other B = 2, 1, 1 hops
        self.assertAlmostEqual(t.loc[("B", "B"), "mean_hops"], 4 / 3)
        # C is alone: no other C
        self.assertEqual(t.loc[("C", "C"), "n_reachable"], 0)
        self.assertTrue(np.isnan(t.loc[("C", "C"), "median_hops"]))

    def test_cut_edge_makes_unreachable(self):
        keep = self.keep.copy()
        keep[list(map(tuple, self.e)).index((5, 6))] = False
        t = hops.type_pair_hops(7, self.e, keep, self.lab).set_index(["type_a", "type_b"])
        self.assertEqual(t.loc[("A", "C"), "n_reachable"], 0)
        self.assertEqual(t.loc[("A", "C"), "frac_reachable"], 0.0)

    def test_permutation_columns(self):
        t = self.table(n_perm=20, seed=3)
        for c in ("perm_mean", "perm_sd", "perm_p_closer", "perm_p_farther"):
            self.assertIn(c, t.columns)
        p = t["perm_p_closer"].dropna()
        self.assertTrue(((p >= 1 / 21) & (p <= 1)).all())

    def test_permutation_detects_clustering(self):
        # two blobs on a line: A A A A A ... B B B B B: A is far from B compared with shuffled labels
        n = 40
        x = np.arange(n) * 10.0
        e, _, r = hops.region_graph(x, np.zeros(n))
        lab = np.array(["A"] * 20 + ["B"] * 20, dtype=object)
        t = hops.type_pair_hops(n, e, r == "", lab, n_perm=50, seed=1).set_index(["type_a", "type_b"])
        self.assertGreater(t.loc[("A", "B"), "mean_hops"], t.loc[("A", "B"), "perm_mean"])
        self.assertLess(t.loc[("A", "B"), "perm_p_farther"], 0.05)
        self.assertGreater(t.loc[("A", "B"), "perm_p_closer"], 0.5)

    def test_paths(self):
        tb = self.lab == "C"
        h, pred = hops.hops_and_paths(7, self.e, self.keep, tb)
        self.assertEqual(h.tolist(), [6, 5, 4, 3, 2, 1, 0])
        self.assertEqual(hops.walk_path(pred, 0), [0, 1, 2, 3, 4, 5, 6])


class TestCutClasses(unittest.TestCase):
    def test_vessel_cut_only_when_listed(self):
        x, y = ring()
        vessel = Point(500, 500).buffer(R_LUMEN, quad_segs=64)
        p = pd.DataFrame([{"unique_region": "R", "layer": "architecture", "label": "vessel", "geometry": vessel}])
        t = np.zeros(len(x), bool)
        t[0] = True
        cols, _, rep = hops.compute_hops(obs_of(x, y), p, {"t": t})                     # default: lumen only
        self.assertIn(int(cols["hops_to_t"].iloc[N_RING // 2]), (1, 2))
        cols, _, rep = hops.compute_hops(obs_of(x, y), p, {"t": t}, cut_classes=[("architecture", "vessel")])
        self.assertEqual(int(cols["hops_to_t"].iloc[N_RING // 2]), N_RING // 2)
        self.assertEqual(rep["parameters"]["cut_classes"], ["architecture:vessel"])


class TestExclude(unittest.TestCase):
    """Ring of 40 cells + a centre cell in a lumen (spokes cut); an exclude box over ring cells 9-11."""

    def setUp(self):
        self.x, self.y = ring()
        self.lumen = Point(500, 500).buffer(R_LUMEN, quad_segs=64)
        self.box = shapely.box(480, 590, 520, 610)
        self.p = pd.concat([polys([self.lumen]), pd.DataFrame(
            [{"unique_region": "R", "layer": "exclude", "label": "artifact", "geometry": self.box}])], ignore_index=True)
        self.t = np.zeros(N_RING + 1, bool)
        self.t[0] = True

    def test_excluded_cells_are_left_out_and_bypassed(self):
        cols, edges, rep = hops.compute_hops(obs_of(self.x, self.y), self.p, {"t": self.t})
        h = cols["hops_to_t"].to_numpy()
        self.assertEqual(sorted(np.flatnonzero(h == hops.EXCLUDED)), [9, 10, 11])
        self.assertEqual(h[8], 8)
        self.assertEqual(h[15], 25)                  # the way past the artifact is closed: around the other side
        self.assertTrue(np.isnan(cols["dist_to_t_px"].to_numpy()[10]))
        r = rep["per_region"][0]
        self.assertEqual((r["n_excluded"], r["n_cells"]), (3, N_RING + 1 - 3))
        self.assertGreater(r["n_cut_exclude"], 0)  # the chord 8-12 across the artifact
        self.assertEqual(set(edges.loc[edges.reason == "exclude", "i"]) | set(edges.loc[edges.reason == "exclude", "j"]),
                         {8, 12})

    def test_keep_excluded(self):
        cols, _, rep = hops.compute_hops(obs_of(self.x, self.y), self.p, {"t": self.t}, drop_excluded=False)
        h = cols["hops_to_t"].to_numpy()
        self.assertEqual((h[10], h[15]), (10, 15))
        self.assertEqual(rep["per_region"][0]["n_excluded"], 0)

    def test_obs_column_also_counts(self):
        o = obs_of(self.x, self.y)
        o["ann_exclude"] = False
        o.iloc[30, o.columns.get_loc("ann_exclude")] = True           # e.g. excluded by an area drawn elsewhere
        ex = hops.excluded_cells(o, self.p)
        self.assertEqual(sorted(np.flatnonzero(ex)), [9, 10, 11, 30])

    def test_type_pairs_ignore_excluded(self):
        o = obs_of(self.x, self.y)
        lab = np.where(np.arange(N_RING + 1) % 2 == 0, "A", "B").astype(object)
        lab[[9, 10, 11]] = "debris"
        lab[N_RING] = None                                   # the centre cell (in the lumen)
        o["celltype"] = lab
        t = hops.type_pairs_by_region(o, self.p, "celltype")
        self.assertNotIn("debris", set(t.type_a) | set(t.type_b))
        ab = t[(t.type_a == "A") & (t.type_b == "B")].iloc[0]
        self.assertEqual((ab["n_a"], ab["n_b"]), (19, 18))   # A: 20 minus cell 10; B: 20 minus cells 9, 11
        t2 = hops.type_pairs_by_region(o, self.p, "celltype", drop_excluded=False)
        self.assertIn("debris", set(t2.type_a))


class TestTool(unittest.TestCase):
    def test_cli_on_synthetic_ring(self):
        import json
        import subprocess
        import sys
        import anndata as ad
        x, y = ring()
        with tempfile.TemporaryDirectory() as d:
            o = obs_of(x, y, region="SLIDE_A_reg001")
            a = ad.AnnData(X=np.c_[np.where(np.arange(len(x)) == 0, 5.0, 0.0)].astype(np.float32), obs=o)
            a.var_names = ["MUC1"]
            a.obs["celltype"] = np.where(np.arange(len(x)) % 2 == 0, "A", "B")
            a.layers["asinh"] = a.X.copy()
            src = os.path.join(d, "in.h5ad")
            a.write_h5ad(src)
            os.makedirs(os.path.join(d, "ann"))
            lumen = Point(500, 500).buffer(R_LUMEN, quad_segs=32)
            fc = {"type": "FeatureCollection", "unique_region": "SLIDE_A_reg001", "features": [
                {"type": "Feature", "id": "l", "geometry": json.loads(shapely.to_geojson(lumen)),
                 "properties": {"objectType": "annotation", "class": "architecture:lumen"}}]}
            with open(os.path.join(d, "ann", "SLIDE_A_reg001.geojson"), "w") as f:
                json.dump(fc, f)
            tool = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools", "compute_hops.py")
            out = os.path.join(d, "res", "out.h5ad")
            r = subprocess.run([sys.executable, tool, "--h5ad", src, "--annotations", os.path.join(d, "ann"),
                                "--marker", "MUC1", "--threshold", "1", "--lining-px", "25", "--types", "celltype",
                                "--n-perm", "3", "--out", out],
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr)
            b = ad.read_h5ad(out)
            self.assertEqual(int(b.obs["hops_to_MUC1_pos"].iloc[N_RING // 2]), N_RING // 2)
            self.assertEqual(int(b.obs["hops_to_lining"].iloc[3]), 0)
            self.assertTrue(os.path.exists(out[:-5] + "_hop_edges.csv"))
            self.assertTrue(os.path.exists(os.path.join(d, "res", "out_hops_qc", "SLIDE_A_reg001_lining.png")))
            pairs = pd.read_csv(out[:-5] + "_type_pairs.csv").set_index(["type_a", "type_b"])
            self.assertEqual(pairs.loc[("A", "B"), "median_hops"], 1.0)    # alternating ring: neighbours
            self.assertEqual(pairs.loc[("A", "A"), "median_hops"], 2.0)
            self.assertTrue(os.path.exists(os.path.join(d, "res", "out_hops_qc", "SLIDE_A_reg001_type_pairs.png")))
            r = subprocess.run([sys.executable, tool, "--h5ad", src, "--annotations", os.path.join(d, "ann"),
                                "--lining-px", "25", "--out", src, "--overwrite"], capture_output=True, text=True)
            self.assertNotEqual(r.returncode, 0)
