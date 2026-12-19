"""Unit tests for phenalizer.annotations (reader, cell assignment), on small synthetic data.

stdlib unittest on purpose (pytest is not in the spacec env); pytest runs them too:
    PYTHONPATH=. python -m unittest tests.test_annotations -v
"""
import json
import os
import tempfile
import unittest

import numpy as np

from shapely.geometry import LineString, MultiPolygon, Polygon

from phenalizer import annotations as ann

REGION = "SLIDE_A_reg001"


def square(x0, y0, size):
    return [[x0, y0], [x0 + size, y0], [x0 + size, y0 + size], [x0, y0 + size], [x0, y0]]


def feature(fid, geometry, cls=None, region=REGION, **props):
    p = {"objectType": "annotation", "unique_region": region, **props}
    if cls is not None:
        layer, label = cls.split(":")
        p.update({"class": cls, "layer": layer, "label": label,
                  "classification": {"names": [layer, label], "color": [1, 2, 3]}})
    return {"type": "Feature", "id": fid, "geometry": geometry, "properties": p}


def collection(features, region=REGION, **extra):
    fc = {"type": "FeatureCollection", "unique_region": region, "slide": "SLIDE_A",
          "offset_px": {"x": 100, "y": 200},
          "coordinates": "full-resolution pixels of the region image; slide = region + offset_px",
          "qupath_version": "0.7.0", "exported": "2026-11-27T13:43:09", "source": "saved image data",
          "features": features}
    fc.update(extra)
    return fc


POLY_HOLE = {"type": "Polygon", "coordinates": [square(0, 0, 100), square(40, 40, 20)]}
MULTI = {"type": "MultiPolygon", "coordinates": [[square(200, 0, 10)], [square(300, 0, 20)]]}
BOWTIE = {"type": "Polygon", "coordinates": [[[0, 0], [10, 10], [10, 0], [0, 10], [0, 0]]]}


class TmpDir(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name

    def tearDown(self):
        self._tmp.cleanup()

    def write(self, fc, name=None):
        path = os.path.join(self.dir, (name or fc.get("unique_region", REGION)) + ".geojson")
        with open(path, "w", encoding="utf-8") as f:
            json.dump(fc, f)
        return path

    def kinds(self, issues):
        return sorted(issues["kind"].tolist())


class TestReadGeojson(TmpDir):
    def test_polygon_with_hole_and_multipolygon(self):
        path = self.write(collection([
            feature("a", POLY_HOLE, "integrity:piece_01"),
            feature("b", MULTI, "architecture:mucosa", name="two parts"),
        ]))
        polys, issues, region = ann.read_geojson(path)
        self.assertEqual(len(polys), 2)
        self.assertTrue(issues.empty, issues)
        a = polys.set_index("feature_id").loc["a"]
        self.assertIsInstance(a["geometry"], Polygon)
        self.assertEqual((a["layer"], a["label"], a["class"]), ("integrity", "piece_01", "integrity:piece_01"))
        self.assertEqual(a["n_holes"], 1)
        self.assertAlmostEqual(a["area_px"], 100 * 100 - 20 * 20)
        self.assertTrue(a["known_class"])
        b = polys.set_index("feature_id").loc["b"]
        self.assertIsInstance(b["geometry"], MultiPolygon)
        self.assertEqual(b["n_polygons"], 2)
        self.assertAlmostEqual(b["area_px"], 100 + 400)
        self.assertEqual(b["name"], "two parts")
        self.assertEqual((b["xmin"], b["ymin"], b["xmax"], b["ymax"]), (200, 0, 320, 20))
        self.assertEqual(region["unique_region"], REGION)
        self.assertEqual((region["offset_x"], region["offset_y"]), (100, 200))
        self.assertEqual(region["slide"], "SLIDE_A")
        self.assertEqual(region["n_features"], 2)
        self.assertEqual(region["n_polygons_kept"], 2)
        self.assertEqual(len(region["md5"]), 32)

    def test_hole_excludes_points(self):
        path = self.write(collection([feature("a", POLY_HOLE, "architecture:lumen")]))
        g = ann.read_geojson(path)[0]["geometry"][0]
        from shapely.geometry import Point
        self.assertTrue(g.contains(Point(10, 10)))
        self.assertFalse(g.contains(Point(50, 50)))   # inside the hole

    def test_empty_features(self):
        polys, issues, region = ann.read_geojson(self.write(collection([])))
        self.assertTrue(polys.empty)
        self.assertEqual(list(polys.columns), ann.POLYGON_COLUMNS)
        self.assertEqual(self.kinds(issues), ["empty_file"])
        self.assertEqual(region["n_features"], 0)

    def test_unclassified_reported_not_kept(self):
        f_none = feature("u1", POLY_HOLE)                      # no class key at all
        f_null = feature("u2", POLY_HOLE)
        f_null["properties"]["class"] = None                   # explicit null (Gson with nulls)
        path = self.write(collection([f_none, f_null, feature("k", MULTI, "exclude:artifact")]))
        polys, issues, region = ann.read_geojson(path)
        self.assertEqual(polys["feature_id"].tolist(), ["k"])
        self.assertEqual(self.kinds(issues), ["unclassified", "unclassified"])
        self.assertEqual(region["n_unclassified"], 2)

    def test_unknown_layer_and_label_reported_but_kept(self):
        path = self.write(collection([
            feature("l", POLY_HOLE, "cell:tcell"),
            feature("m", MULTI, "architecture:crypt"),
            feature("p", MULTI, "integrity:fold"),
        ]))
        polys, issues, _ = ann.read_geojson(path)
        self.assertEqual(len(polys), 3)
        self.assertFalse(polys["known_class"].any())
        by_id = dict(zip(issues["feature_id"], issues["kind"]))
        self.assertEqual(by_id, {"l": "unknown_layer", "m": "unknown_label", "p": "unknown_label"})

    def test_bad_class_not_kept(self):
        f = feature("x", POLY_HOLE)
        f["properties"]["class"] = "integrity:piece:01"
        polys, issues, _ = ann.read_geojson(self.write(collection([f])))
        self.assertTrue(polys.empty)
        self.assertEqual(self.kinds(issues), ["bad_class"])

    def test_class_from_qupath_classification(self):
        f = feature("q", POLY_HOLE)
        f["properties"]["classification"] = {"names": ["architecture", "submucosa"], "color": [0, 0, 0]}
        f2 = feature("r", MULTI)
        f2["properties"]["classification"] = {"name": "pathology: dysplasia", "color": [0, 0, 0]}
        polys, issues, _ = ann.read_geojson(self.write(collection([f, f2])))
        self.assertTrue(issues.empty, issues)
        self.assertEqual(polys["class"].tolist(), ["architecture:submucosa", "pathology:dysplasia"])

    def test_class_whitespace_normalised(self):
        f = feature("w", POLY_HOLE)
        f["properties"]["class"] = " architecture : lumen "
        polys, issues, _ = ann.read_geojson(self.write(collection([f])))
        self.assertTrue(issues.empty, issues)
        self.assertEqual(polys["class"][0], "architecture:lumen")

    def test_invalid_geometry_repaired(self):
        polys, issues, _ = ann.read_geojson(self.write(collection([feature("bt", BOWTIE, "architecture:mucosa")])))
        self.assertEqual(len(polys), 1)
        row = polys.iloc[0]
        self.assertTrue(row["repaired"])
        self.assertTrue(row["geometry"].is_valid)
        self.assertGreater(row["area_px"], 0)
        self.assertEqual(self.kinds(issues), ["repaired"])
        self.assertIn("Self-intersection", issues["detail"][0])

    def test_lines_points_not_areas(self):
        path = self.write(collection([
            feature("pt", {"type": "Point", "coordinates": [1, 2]}, "architecture:lumen"),
            feature("ln", {"type": "LineString", "coordinates": [[0, 0], [5, 5]]}, "architecture:lumen"),
        ]))
        polys, issues, _ = ann.read_geojson(path)
        self.assertTrue(polys.empty)
        self.assertEqual(self.kinds(issues), ["not_an_area", "not_an_area"])

    def test_geometry_collection_keeps_polygons(self):
        gc = {"type": "GeometryCollection", "geometries": [
            {"type": "Polygon", "coordinates": [square(0, 0, 10)]},
            {"type": "LineString", "coordinates": [[0, 0], [5, 5]]}]}
        polys, issues, _ = ann.read_geojson(self.write(collection([feature("gc", gc, "architecture:lumen")])))
        self.assertEqual(len(polys), 1)
        self.assertAlmostEqual(polys["area_px"][0], 100)
        self.assertEqual(self.kinds(issues), ["geometry_collection"])

    def test_unreadable_and_empty_geometry(self):
        path = self.write(collection([
            feature("bad", {"type": "Polygon", "coordinates": [[[0, 0], [1]]]}, "architecture:lumen"),
            feature("none", None, "architecture:lumen"),
            feature("empty", {"type": "Polygon", "coordinates": []}, "architecture:lumen"),
        ]))
        polys, issues, _ = ann.read_geojson(path)
        self.assertTrue(polys.empty)
        self.assertEqual(dict(zip(issues["feature_id"], issues["kind"])),
                         {"bad": "unreadable_geometry", "none": "unreadable_geometry", "empty": "empty_geometry"})

    def test_region_mismatch_and_duplicate_id(self):
        path = self.write(collection([
            feature("a", POLY_HOLE, "architecture:lumen", region="OTHER_reg002"),
            feature("a", MULTI, "architecture:mucosa"),
        ], region="OTHER_reg002"), name=REGION)
        polys, issues, region = ann.read_geojson(path)
        self.assertEqual(region["unique_region"], REGION)       # the file name decides
        self.assertEqual(len(polys), 2)
        self.assertEqual(self.kinds(issues), ["duplicate_id", "region_mismatch", "region_mismatch"])

    def test_detections_not_kept(self):
        f = feature("d", POLY_HOLE, "architecture:lumen")
        f["properties"]["objectType"] = "detection"
        polys, issues, _ = ann.read_geojson(self.write(collection([f])))
        self.assertTrue(polys.empty)
        self.assertEqual(self.kinds(issues), ["not_annotation"])

    def test_not_a_feature_collection(self):
        path = os.path.join(self.dir, "x.geojson")
        with open(path, "w") as f:
            json.dump({"type": "Feature"}, f)
        with self.assertRaises(ann.AnnotationError):
            ann.read_geojson(path)
        with open(path, "w") as f:
            f.write("{not json")
        with self.assertRaises(ann.AnnotationError):
            ann.read_geojson(path)


class TestReadFolder(TmpDir):
    def write_summary(self, lines):
        with open(os.path.join(self.dir, ann.SUMMARY_NAME), "w") as f:
            f.write("unique_region,n_annotations,n_unclassified,classes,warnings,file\n" + "\n".join(lines) + "\n")

    def test_folder_with_summary(self):
        self.write(collection([feature("a", POLY_HOLE, "integrity:piece_01"), feature("u", MULTI)]))
        self.write(collection([], region="SLIDE_A_reg002"))
        self.write_summary([
            f'{REGION},2,1,"integrity:piece_01=1 (none)=1","unclassified annotation",{REGION}.geojson',
            'SLIDE_A_reg002,0,0,"","",SLIDE_A_reg002.geojson',
        ])
        polys, issues, regions, summary = ann.read_annotations(self.dir)
        self.assertEqual(regions["unique_region"].tolist(), [REGION, "SLIDE_A_reg002"])
        self.assertEqual(len(polys), 1)
        self.assertEqual(len(summary), 2)
        self.assertEqual(self.kinds(issues), ["empty_file", "summary_warning", "unclassified"])

    def test_summary_mismatches(self):
        self.write(collection([feature("a", POLY_HOLE, "integrity:piece_01")]))
        self.write(collection([], region="SLIDE_A_reg002"))
        self.write_summary([f'{REGION},3,1,"","",{REGION}.geojson',
                            'SLIDE_A_reg009,0,0,"","",SLIDE_A_reg009.geojson'])
        _, issues, _, _ = ann.read_annotations(self.dir)
        self.assertEqual(self.kinds(issues), ["empty_file", "summary_count", "summary_missing",
                                              "summary_no_file", "summary_unclassified"])

    def test_folder_without_summary_and_list_of_paths(self):
        p1 = self.write(collection([feature("a", POLY_HOLE, "integrity:piece_01")]))
        polys, issues, regions, summary = ann.read_annotations(self.dir)
        self.assertIsNone(summary)
        self.assertTrue(issues.empty)
        polys2, _, _, _ = ann.read_annotations([p1])
        self.assertEqual(polys["class"].tolist(), polys2["class"].tolist())

    def test_empty_folder(self):
        polys, issues, regions, summary = ann.read_annotations(self.dir)
        self.assertTrue(polys.empty and issues.empty and regions.empty)
        self.assertEqual(list(polys.columns), ann.POLYGON_COLUMNS)


class TestHelpers(TmpDir):
    def test_known_classes(self):
        self.assertTrue(ann.is_known_class("integrity", "piece_12"))
        self.assertTrue(ann.is_known_class("integrity", "tear"))
        self.assertFalse(ann.is_known_class("integrity", "break"))      # first scheme, no longer a class
        for lab in ("adjacent_healthy", "intestinal_metaplasia", "dysplasia", "carcinoma"):
            self.assertTrue(ann.is_known_class("pathology", lab))
        for lab in ("lumen", "lymphoid", "mucosa", "submucosa", "muscularis"):
            self.assertTrue(ann.is_known_class("architecture", lab))
        self.assertTrue(ann.is_known_class("niche", "perivascular"))
        self.assertTrue(ann.is_known_class("integrity", "piece_1"))
        self.assertTrue(ann.is_known_class("integrity", "piece_123"))
        self.assertFalse(ann.is_known_class("integrity", "piece_"))
        self.assertTrue(ann.is_known_class("exclude", "artifact"))
        self.assertFalse(ann.is_known_class("architecture", "artifact"))
        self.assertFalse(ann.is_known_class("cell", "tcell"))

    def test_counts_and_overlaps(self):
        path = self.write(collection([
            feature("m", {"type": "Polygon", "coordinates": [square(0, 0, 100)]}, "architecture:mucosa"),
            feature("l", {"type": "Polygon", "coordinates": [square(50, 50, 100)]}, "architecture:lumen"),
            feature("p", {"type": "Polygon", "coordinates": [square(0, 0, 100)]}, "integrity:piece_01"),
            feature("s", {"type": "Polygon", "coordinates": [square(100, 0, 10)]}, "architecture:submucosa"),
        ]))
        polys = ann.read_geojson(path)[0]
        counts = ann.class_counts(polys).set_index("class")
        self.assertEqual(counts.loc["architecture:mucosa", "n"], 1)
        self.assertAlmostEqual(counts.loc["architecture:submucosa", "area_px"], 100)
        ov = ann.overlaps_within_layer(polys)
        # only m/l overlap by area; s touches m along an edge (area 0); p is another layer
        self.assertEqual(len(ov), 1)
        self.assertEqual({ov["feature_a"][0], ov["feature_b"][0]}, {"m", "l"})
        self.assertAlmostEqual(ov["overlap_px"][0], 50 * 50)



def vals(series):
    """Values as a list, NA as None."""
    return [None if v != v or v is None else v for v in series.astype(object)]


def rect(x0, y0, x1, y1):
    return {"type": "Polygon", "coordinates": [[[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]}


def cells(points, region=REGION):
    """obs with x, y in pixel-index convention (the polygon test adds pixel_center = 0.5)."""
    import pandas as pd
    return pd.DataFrame({"unique_region": [region] * len(points),
                         "x": [p[0] for p in points], "y": [p[1] for p in points]},
                        index=[f"c{i}" for i in range(len(points))])


class TestAssign(TmpDir):
    """Layout (region pixels): mucosa 0-100 x 0-100, lumen 40-60 inside it, submucosa 100-200,
    piece_2 0-200, piece_10 150-300 (overlap 150-200; drawn pieces = first scheme), break 250-300 (first
    scheme: now an added integrity label), fold 0-10, artifact 0-20 and debris 10-30."""

    def setUp(self):
        super().setUp()
        self.write(collection([
            feature("muc", rect(0, 0, 100, 100), "architecture:mucosa"),
            feature("lum", rect(40, 40, 60, 60), "architecture:lumen"),
            feature("sub", rect(100, 0, 200, 100), "architecture:submucosa"),
            feature("cry", rect(80, 0, 120, 100), "architecture:crypt"),      # added label
            feature("p2", rect(0, 0, 200, 100), "integrity:piece_2"),
            feature("p10", rect(150, 0, 300, 100), "integrity:piece_10"),
            feature("brk", rect(250, 0, 300, 100), "integrity:break"),
            feature("fold", rect(0, 0, 10, 10), "integrity:fold"),
            feature("art", rect(0, 0, 20, 20), "exclude:artifact"),
            feature("deb", rect(10, 10, 30, 30), "exclude:debris"),
            feature("tc", rect(0, 0, 300, 100), "cell:tcell"),                 # unknown layer
        ]))
        self.polys, self.issues, self.regions, _ = ann.read_annotations(self.dir)

    def assign(self, obs, **kw):
        return ann.assign_cells(obs, self.polys, self.regions, **kw)

    def test_architecture_overlap_order(self):
        obs = cells([(50, 50), (20, 70), (150, 50), (90, 50), (110, 50), (350, 50), (5, 5)])
        col, rep = self.assign(obs)
        self.assertEqual(vals(col["ann_architecture"]),
                         ["lumen", "mucosa", "submucosa", "mucosa", "submucosa", None, "mucosa"])
        self.assertEqual(list(col["ann_architecture"].cat.categories), ["lumen", "mucosa", "submucosa", "crypt"])
        # overlaps: (50,50) lumen+mucosa; (90,50) mucosa+crypt; (110,50) submucosa+crypt
        self.assertEqual(rep["overlaps"]["architecture"], {"lumen+mucosa": 1, "mucosa+crypt": 1, "submucosa+crypt": 1})
        self.assertEqual(rep["per_region"][0]["n_overlap_architecture"], 3)

    def test_custom_order_and_unknown_label_first(self):
        obs = cells([(50, 50), (90, 50)])
        col, _ = self.assign(obs, architecture_order=["crypt", "mucosa", "lumen"])
        self.assertEqual(col["ann_architecture"].tolist(), ["mucosa", "crypt"])

    def test_integrity(self):
        obs = cells([(50, 50), (175, 50), (275, 50), (5, 5), (350, 50)])
        col, rep = self.assign(obs)
        self.assertEqual(vals(col["ann_integrity_piece"]),
                         ["piece_2", "piece_2", "piece_10", "piece_2", None])
        self.assertEqual(list(col["ann_integrity_piece"].cat.categories), ["piece_2", "piece_10"])  # numeric order
        self.assertEqual(vals(col["ann_integrity_other"]), [None, None, "break", "fold", None])
        self.assertTrue(col["ann_tear_distance_px"].isna().all())         # no tears drawn
        self.assertFalse(col["ann_integrity_tear"].any())
        self.assertEqual(rep["per_region"][0]["piece_source"], "drawn piece areas")
        self.assertEqual(rep["overlaps"]["integrity_piece"], {"piece_2+piece_10": 1})

    def test_exclude_reason(self):
        obs = cells([(5, 5), (15, 15), (25, 25), (50, 50)])
        col, rep = self.assign(obs)
        self.assertEqual(col["ann_exclude"].tolist(), [True, True, True, False])
        self.assertEqual(vals(col["ann_exclude_reason"]),
                         ["artifact", "artifact;debris", "debris", None])
        self.assertEqual(rep["overlaps"]["exclude"], {"artifact+debris": 1})

    def test_warnings_unknown_layer_and_label(self):
        _, rep = self.assign(cells([(1, 1)]))
        w = " ".join(rep["warnings"])
        self.assertIn("layer 'cell' ignored", w)
        self.assertIn("'architecture:crypt' kept", w)
        self.assertIn("'integrity:fold' kept", w)
        self.assertIn("'exclude:debris' kept", w)

    def test_pixel_center_and_edges(self):
        # mucosa covers [0, 100); pixel 99 (centre 99.5) is inside, pixel 100 (centre 100.5) is submucosa.
        # Without the shift, x = 100 lies on the shared edge and both would count.
        col, rep = self.assign(cells([(99, 50), (100, 50)]))
        self.assertEqual(col["ann_architecture"].tolist()[:2], ["mucosa", "submucosa"])
        col0, _ = self.assign(cells([(100, 50)]), pixel_center=0.0)
        self.assertEqual(col0["ann_architecture"].tolist(), ["mucosa"])    # on the edge: inside both, mucosa ranks higher

    def test_hole_is_outside(self):
        self.write(collection([feature("m", POLY_HOLE, "architecture:mucosa")], region="SLIDE_A_reg002"))
        polys, _, regions, _ = ann.read_annotations(self.dir)
        obs = cells([(10, 10), (49, 49)], region="SLIDE_A_reg002")
        col, _ = ann.assign_cells(obs, polys, regions)
        self.assertEqual(vals(col["ann_architecture"]),
                         ["mucosa", None])

    def test_annotated_flag(self):
        import pandas as pd
        self.write(collection([], region="SLIDE_A_reg002"))                   # empty file
        self.write(collection([feature("u", MULTI)], region="SLIDE_A_reg003"))  # only unclassified
        polys, _, regions, _ = ann.read_annotations(self.dir)
        obs = pd.concat([cells([(50, 50)]), cells([(50, 50)], "SLIDE_A_reg002"),
                         cells([(50, 50)], "SLIDE_A_reg003"), cells([(50, 50)], "SLIDE_A_reg004")])
        obs.index = [f"c{i}" for i in range(len(obs))]
        col, rep = ann.assign_cells(obs, polys, regions)
        self.assertEqual(col["ann_annotated"].tolist(), [True, False, False, False])
        self.assertEqual(col["ann_architecture"].isna().tolist(), [False, True, True, True])
        self.assertEqual(rep["regions_not_annotated"], ["SLIDE_A_reg002", "SLIDE_A_reg003", "SLIDE_A_reg004"])
        self.assertTrue(any("SLIDE_A_reg002: file has no usable annotation" in w for w in rep["warnings"]))
        col2, rep2 = ann.assign_cells(obs, polys, regions, annotated_regions=["SLIDE_A_reg002", "SLIDE_A_reg009"])
        self.assertEqual(col2["ann_annotated"].tolist(), [True, True, False, False])
        self.assertTrue(any("SLIDE_A_reg009: in annotated_regions but no annotation file" in w
                            for w in rep2["warnings"]))
        self.assertEqual(rep2["counts"]["ann_architecture"], {"NA": 1, "lumen": 1})

    def test_cells_of_other_regions_untouched(self):
        col, _ = self.assign(cells([(50, 50)], region="OTHER_reg001"))
        self.assertFalse(col["ann_annotated"].iloc[0])
        self.assertTrue(col["ann_architecture"].isna().all())
        self.assertFalse(col["ann_exclude"].iloc[0])

    def test_missing_columns(self):
        with self.assertRaises(KeyError):
            self.assign(cells([(1, 1)]).drop(columns="x"))


class TestAnnotateAdata(TmpDir):
    def make_adata(self):
        import anndata as ad
        import numpy as np
        obs = cells([(50, 50), (20, 70), (150, 50), (5, 5), (350, 50)])
        obs.index = ["0", "1", "2", "3", "4"]                       # old format: names like "0", "1"
        return ad.AnnData(X=np.zeros((5, 2), dtype=np.float32), obs=obs)

    def test_h5ad_roundtrip_and_input_unchanged(self):
        import anndata as ad
        self.write(collection([
            feature("muc", rect(0, 0, 100, 100), "architecture:mucosa"),
            feature("lum", rect(40, 40, 60, 60), "architecture:lumen"),
            feature("art", rect(0, 0, 10, 10), "exclude:artifact"),
            feature("tc", rect(0, 0, 10, 10), "cell:tcell"),
        ]))
        a = self.make_adata()
        out, rep, tables = ann.annotate_adata(a, self.dir)
        self.assertNotIn("ann_architecture", a.obs)                  # copy=True: input untouched
        path = os.path.join(self.dir, "out.h5ad")
        out.write_h5ad(path)
        b = ad.read_h5ad(path)
        self.assertEqual(vals(b.obs["ann_architecture"]),
                         ["lumen", "mucosa", None, "mucosa", None])
        self.assertEqual(b.obs["ann_exclude"].tolist(), [False, False, False, True, False])
        self.assertEqual(b.obs["ann_annotated"].dtype, bool)
        u = b.uns["annotations"]
        self.assertEqual(list(u["files"]["unique_region"]), [REGION])
        self.assertEqual(len(u["files"]["md5"][0]), 32)
        self.assertEqual(list(u["parameters"]["orders"]["architecture"]),
                         ["lumen", "lymphoid", "mucosa", "submucosa", "muscularis"])
        self.assertTrue(any("cell" in w for w in u["warnings"]))
        self.assertEqual(int(u["counts"]["ann_architecture"]["lumen"]), 1)

    def test_empty_folder(self):
        import anndata as ad
        a = self.make_adata()
        out, rep, _ = ann.annotate_adata(a, self.dir)
        self.assertFalse(out.obs["ann_annotated"].any())
        path = os.path.join(self.dir, "out.h5ad")
        out.write_h5ad(path)
        ad.read_h5ad(path)

    def test_cli_never_overwrites_input(self):
        import subprocess
        import sys
        self.write(collection([feature("muc", rect(0, 0, 100, 100), "architecture:mucosa")]))
        src = os.path.join(self.dir, "in.h5ad")
        self.make_adata().write_h5ad(src)
        tool = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools", "import_annotations.py")
        run = lambda *args: subprocess.run([sys.executable, tool, "--h5ad", src, "--annotations", self.dir, *args],
                                           capture_output=True, text=True)
        r = run("--out", src, "--overwrite")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("never overwritten", r.stderr)
        out = os.path.join(self.dir, "res", "out.h5ad")
        r = run("--out", out)
        self.assertEqual(r.returncode, 0, r.stderr)
        for suffix in ("_annotation_issues.csv", "_annotation_regions.csv", "_annotation_counts.csv"):
            self.assertTrue(os.path.exists(out[:-5] + suffix))
        r = run("--out", out)
        self.assertNotEqual(r.returncode, 0)                        # exists, no --overwrite



def vline(x, y0, y1):
    return {"type": "LineString", "coordinates": [[x, y0], [x, y1]]}


def grid(x0, x1, y0, y1, step=8):
    return [(x, y) for x in range(x0, x1 + 1, step) for y in range(y0, y1 + 1, step)]


class TestTearsAndPieces(TmpDir):
    """Cells: blob A x 0-200 (26 x 13 cells, step 8), blob B x 300-380 (11 x 13), 5 loose cells at x 600-632.
    The frame is the bounding box of cells and tears (+1 px); tear ends are extended straight to it."""

    def setUp(self):
        super().setUp()
        self.pts = grid(0, 200, 0, 96) + grid(300, 380, 0, 96) + [(600 + 8 * i, 40) for i in range(5)]

    def run_with(self, features, points=None, **kw):
        self.write(collection(features))
        polys, issues, regions, _ = ann.read_annotations(self.dir)
        col, rep = ann.assign_cells(cells(points or self.pts), polys, regions, **kw)
        return col, rep, issues

    def counts(self, col):
        return col["ann_integrity_piece"].astype(str).value_counts().to_dict()

    def test_reader_keeps_tear_lines(self):
        multi = {"type": "MultiLineString", "coordinates": [[[0, 0], [5, 5]], [[10, 10], [20, 20]]]}
        path = self.write(collection([feature("t1", vline(100, -50, 150), "integrity:tear"),
                                      feature("t2", multi, "integrity:tear"),
                                      feature("t3", rect(0, 0, 10, 10), "integrity:tear"),
                                      feature("l", vline(1, 2, 3), "architecture:mucosa")]))
        polys, issues, _ = ann.read_geojson(path)
        self.assertEqual(polys["feature_id"].tolist(), ["t1", "t2"])
        self.assertEqual(polys["area_px"].tolist(), [0.0, 0.0])
        self.assertEqual(polys["n_polygons"].tolist(), [1, 2])
        self.assertEqual(dict(zip(issues["feature_id"], issues["kind"])), {"t3": "tear_not_line", "l": "not_an_area"})

    def test_no_tear_one_piece_despite_gaps(self):
        col, rep, _ = self.run_with([feature("m", rect(0, 0, 50, 50), "architecture:mucosa")])
        self.assertEqual(self.counts(col), {"piece_01": 486})
        r = rep["per_region"][0]
        self.assertEqual((r["piece_source"], r["n_pieces"]), ("no tears: one piece", 1))

    def test_tear_through_the_tissue(self):
        col, rep, _ = self.run_with([feature("t", vline(100, -50, 150), "integrity:tear")])
        self.assertEqual(self.counts(col), {"piece_01": 169 + 143 + 5, "piece_02": 169})
        x = cells(self.pts)["x"].to_numpy()
        piece = col["ann_integrity_piece"].astype(str).to_numpy()
        self.assertEqual(set(piece[x < 100]), {"piece_02"})
        self.assertEqual(set(piece[x > 100]), {"piece_01"})
        self.assertTrue(rep["tears"][0]["separates"])
        self.assertEqual(rep["tears"][0]["extensions"], "(100, -50) +1 px; (100, 150) +1 px")  # frame margin 1 px
        self.assertEqual(rep["tears"][0]["extension_cells_passed"], 0)

    def test_tear_along_a_gap_separates(self):
        col, rep, _ = self.run_with([feature("t", vline(250, -10, 110), "integrity:tear")])
        self.assertEqual(self.counts(col), {"piece_01": 338, "piece_02": 148})
        self.assertTrue(rep["tears"][0]["separates"])
        self.assertEqual(rep["tears"][0]["extension_cells_passed"], 0)

    def test_short_tear_is_extended_past_the_tissue(self):
        # drawn only from y = 110 (just past the bottom edge of the tissue) to y = -10 (just past the top)
        col, rep, _ = self.run_with([feature("t", vline(250, 110, -10), "integrity:tear")],
                                    points=self.pts + [(250, 300)])   # a far cell makes the frame taller
        self.assertEqual(self.counts(col)["piece_02"], 148 + 1)   # B + loose cells + the far cell (x 250.5)
        t = rep["tears"][0]
        self.assertTrue(t["separates"])
        self.assertIn("(250, 110) +", t["extensions"])
        self.assertEqual(t["extension_cells_passed"], 1)          # the extension runs to the far cell
        self.assertTrue(any("passes 1 cell(s)" in w for w in rep["warnings"]))

    def test_tear_ending_inside_is_extended_and_reported(self):
        col, rep, _ = self.run_with([feature("t", vline(100, -50, 50), "integrity:tear")])
        self.assertEqual(self.counts(col), {"piece_01": 317, "piece_02": 169})
        t = rep["tears"][0]
        self.assertIn("(100, 50) +", t["extensions"])
        self.assertEqual(t["extension_cells_passed"], 14)         # x = 96 and 104, y = 48 ... 96 (within 10 px)
        self.assertTrue(any("does the tear end there?" in w for w in rep["warnings"]))

    def test_no_extension_option(self):
        col, rep, _ = self.run_with([feature("t", vline(100, -50, 50), "integrity:tear")], extend_tears=False)
        self.assertEqual(self.counts(col), {"piece_01": 486})
        self.assertFalse(rep["tears"][0]["separates"])
        self.assertTrue(any("does not separate any cells" in w for w in rep["warnings"]))

    def test_t_junction_stops_at_the_other_tear(self):
        feats = [feature("v", vline(100, -50, 150), "integrity:tear"),
                 feature("h", {"type": "LineString", "coordinates": [[-50, 52], [60, 52]]}, "integrity:tear")]
        col, rep, _ = self.run_with(feats)
        # left half split at y = 52 (rows 0-48: 7 rows, 56-96: 6 rows, 13 columns); right side unchanged
        self.assertEqual(self.counts(col), {"piece_01": 317, "piece_02": 91, "piece_03": 78})
        self.assertTrue(all(t["separates"] for t in rep["tears"]))
        self.assertEqual(rep["tears"][1]["extension_cells_passed"], 14)  # x = 52 ... 100, rows y = 48 and 56

    def test_tears_crossing_twice_warned(self):
        zig = {"type": "LineString", "coordinates": [[90, -50], [110, 30], [90, 70], [110, 150]]}
        col, rep, _ = self.run_with([feature("v", vline(100, -50, 150), "integrity:tear"),
                                     feature("z", zig, "integrity:tear")])
        self.assertTrue(any("cross 3 times" in w for w in rep["warnings"]))
        self.assertGreater(rep["per_region"][0]["n_pieces"], 2)          # slivers between the lines

    def test_t_junction_on_a_slanted_tear_closes(self):
        # an extension meeting a slanted line: the meeting point is computed in floating point and can miss the
        # line by rounding; without the overshoot about half of these T-junctions stayed open (2 pieces, not 3)
        xs, ys = np.meshgrid(np.arange(0, 201, 8), np.arange(0, 97, 8))
        px, py = xs.ravel() + 0.5, ys.ravel() + 0.5
        rng = np.random.default_rng(1)
        for _ in range(40):
            a, b, xv = rng.uniform(20, 40), rng.uniform(60, 80), rng.uniform(60, 140)
            slanted = LineString([(-20, a), (230, b)])
            from_below = LineString([(xv, 120), (xv, 90)])            # ends below the slanted line
            _, info = ann.tear_pieces(px, py, [slanted, from_below])
            self.assertEqual(info["n_pieces"], 3, (a, b, xv))

    def test_end_at_the_frame_is_not_extended_along_it(self):
        # the line reaches the frame (bottom = y 111) and its last 40 px run along it: joined to the frame,
        # not extended 340 px along the edge past the cell at (450, 105)
        hook = {"type": "LineString", "coordinates": [[250, -10], [250, 110], [290, 110]]}
        col, rep, _ = self.run_with([feature("t", hook, "integrity:tear")], points=self.pts + [(450, 105)])
        self.assertEqual(self.counts(col), {"piece_01": 338, "piece_02": 149})
        t = rep["tears"][0]
        self.assertIn("(290, 110) +1 px", t["extensions"])
        self.assertEqual(t["extension_cells_passed"], 0)
        self.assertFalse(any("passes" in w for w in rep["warnings"]))

    def test_tear_crossing_itself_warned(self):
        loop = {"type": "LineString", "coordinates": [[100, -50], [100, 60], [150, 60], [150, 30], [50, 30]]}
        col, rep, _ = self.run_with([feature("t", loop, "integrity:tear")])
        self.assertTrue(any("crosses itself" in w for w in rep["warnings"]))
        self.assertTrue(rep["tears"][0]["crosses_itself"])
        _, rep2, _ = self.run_with([feature("t", vline(100, -50, 150), "integrity:tear")])
        self.assertFalse(rep2["tears"][0]["crosses_itself"])

    def test_tear_outside_all_cells(self):
        _, rep, _ = self.run_with([feature("t", vline(700, -50, 150), "integrity:tear")])
        self.assertFalse(rep["tears"][0]["separates"])

    def test_cell_on_the_tear_goes_to_a_piece(self):
        col, rep, _ = self.run_with([feature("t", vline(100.5, -50, 150), "integrity:tear")],
                                    points=self.pts + [(100, 52)])
        self.assertEqual(rep["per_region"][0]["n_cells_on_tear"], 1)
        self.assertEqual(col["ann_integrity_piece"].iloc[-1], "piece_01")   # higher-ranked side

    def test_tear_distance_and_near_flag(self):
        col, _, _ = self.run_with([feature("t", vline(100, -50, 150), "integrity:tear")], near_tear_px=5)
        pts = cells(self.pts)
        d = col["ann_tear_distance_px"].to_numpy()
        i96 = int(np.flatnonzero((pts.x == 96).to_numpy() & (pts.y == 0).to_numpy())[0])
        self.assertAlmostEqual(d[i96], 3.5)                     # 96 + 0.5 -> 100
        self.assertEqual(int(col["ann_integrity_tear"].sum()), 2 * 13)  # x = 96 and 104 (4.5 px)

    def test_qc_figure(self):
        col, rep, _ = self.run_with([feature("t", vline(100, -50, 150), "integrity:tear"),
                                     feature("m", rect(0, 0, 50, 50), "architecture:mucosa"),
                                     feature("a", rect(0, 0, 10, 10), "exclude:artifact")],
                                    return_geometry=True)
        polys = ann.read_annotations(self.dir)[0]
        out = ann.qc_figure(REGION, cells(self.pts), col, polys, os.path.join(self.dir, "qc", "r.png"),
                            geometry=rep["geometry"][REGION])
        self.assertGreater(os.path.getsize(out), 10000)

    def test_niche_layer_independent(self):
        feats = [feature("s", rect(0, 0, 100, 100), "architecture:submucosa"),
                 feature("n", rect(40, 0, 60, 100), "niche:perivascular")]
        col, _, _ = self.run_with(feats, points=[(10, 10), (50, 10)])
        self.assertEqual(vals(col["ann_architecture"]), ["submucosa", "submucosa"])
        self.assertEqual(vals(col["ann_niche"]), [None, "perivascular"])

    def test_pathology_order(self):
        feats = [feature("h", rect(0, 0, 100, 100), "pathology:adjacent_healthy"),
                 feature("d", rect(50, 0, 150, 100), "pathology:dysplasia"),
                 feature("c", rect(90, 0, 120, 100), "pathology:carcinoma"),
                 feature("im", rect(0, 0, 30, 100), "pathology:intestinal_metaplasia")]
        col, rep, _ = self.run_with(feats, points=[(10, 10), (40, 10), (70, 10), (100, 10), (130, 10)])
        self.assertEqual(vals(col["ann_pathology"]),
                         ["intestinal_metaplasia", "adjacent_healthy", "dysplasia", "carcinoma", "dysplasia"])
        self.assertEqual(rep["overlaps"]["pathology"],
                         {"carcinoma+dysplasia": 1, "dysplasia+adjacent_healthy": 1,   # x=100 -> 100.5: outside healthy
                          "intestinal_metaplasia+adjacent_healthy": 1})



LUNG_CSV = """# comment line
layer,label,color_rgb_hex,draw,cut_graph,description
integrity,tear,FFFFFF,line,no,tear
architecture,airway,00C8FF,area,yes,airway lumen
architecture,vessel,EA5451,area,yes,vessel lumen
architecture,bronchus,9D7220,area,no,bronchial wall
architecture,alveolar,009AA9,area,no,alveoli
lymphoid,BALT,7876B6,area,no,"BALT, around bronchi"
lymphoid,lymphoid,FFB0AC,area,no,other
exclude,artifact,808080,area,no,"debris, aggregates"
"""


class TestClassScheme(TmpDir):
    def scheme(self, text=LUNG_CSV):
        path = os.path.join(self.dir, "qupath_classes.csv")
        with open(path, "w") as f:
            f.write(text)
        return ann.read_class_scheme(path)

    def test_read(self):
        sc = self.scheme()
        self.assertEqual(sc.area_layers, ("architecture", "lymphoid"))
        self.assertEqual(sc.orders["architecture"], ("airway", "vessel", "bronchus", "alveolar"))
        self.assertEqual(sc.cut_classes, [("architecture", "airway"), ("architecture", "vessel")])
        self.assertIn("ann_lymphoid", sc.obs_columns)
        self.assertNotIn("ann_pathology", sc.obs_columns)
        self.assertTrue(sc.is_known("lymphoid", "BALT"))
        self.assertFalse(sc.is_known("architecture", "mucosa"))
        self.assertTrue(sc.is_known("integrity", "piece_03"))          # first scheme still read
        self.assertEqual(sc.colors["architecture:vessel"], (234, 84, 81))

    def test_project_files(self):
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        # copies of projects/TopGut_PCF_analysis and projects/ITCAIM qupath_classes.csv (project folders are private since 2026-12-19)
        topgut = ann.read_class_scheme(os.path.join(root, "tests", "data", "qupath_classes_topgut.csv"))
        self.assertEqual(topgut.rows, ann.DEFAULT_SCHEME.rows)          # built-in = TopGut file
        lung = ann.read_class_scheme(os.path.join(root, "tests", "data", "qupath_classes_mouse_lung.csv"))
        self.assertEqual(lung.area_layers, ("architecture", "lymphoid", "background"))
        self.assertEqual(lung.cut_classes, [("architecture", "airway"), ("architecture", "vessel"),
                                            ("architecture", "alveolar"), ("background", "auto")])

    def test_errors(self):
        head = "layer,label,color_rgb_hex,draw,cut_graph\n"
        for bad in ("architecture,airway,00C8FF,line,yes\n",                 # only tear may be a line
                    "architecture,airway,00C8F,area,yes\n",                  # colour
                    "architecture,airway,00C8FF,area,yes\narchitecture,airway,00C8FF,area,yes\n",
                    "architecture,airway,00C8FF,polygon,yes\n"):
            with self.assertRaises(ValueError):
                self.scheme(head + bad)
        with self.assertRaises(ValueError):
            self.scheme("layer,name,color\nx,y,000000\n")

    def test_assign_with_lung_scheme(self):
        sc = self.scheme()
        self.write(collection([
            feature("aw", rect(0, 0, 20, 100), "architecture:airway"),
            feature("br", rect(0, 0, 60, 100), "architecture:bronchus"),
            feature("al", rect(60, 0, 200, 100), "architecture:alveolar"),
            feature("ba", rect(20, 0, 80, 100), "lymphoid:BALT"),
            feature("mu", rect(150, 0, 200, 100), "architecture:mucosa"),          # gut class: added label
            feature("pa", rect(150, 0, 200, 100), "pathology:dysplasia"),          # gut layer: unknown here
        ]))
        polys, issues, regions, _ = ann.read_annotations(self.dir, scheme=sc)
        self.assertEqual(dict(zip(issues.feature_id, issues.kind)), {"mu": "unknown_label", "pa": "unknown_layer"})
        obs = cells([(10, 50), (40, 50), (70, 50), (170, 50)])
        col, rep = ann.assign_cells(obs, polys, regions, scheme=sc)
        self.assertEqual(list(col.columns), sc.obs_columns)
        self.assertEqual(vals(col["ann_architecture"]), ["airway", "bronchus", "alveolar", "alveolar"])
        self.assertEqual(vals(col["ann_lymphoid"]), [None, "BALT", "BALT", None])
        self.assertTrue(any("layer 'pathology' ignored" in w for w in rep["warnings"]))
        self.assertEqual(rep["class_scheme"]["area_layers"], ["architecture", "lymphoid"])
        out = ann.qc_figure(REGION, obs, col, polys, os.path.join(self.dir, "qc.png"), scheme=sc)
        self.assertGreater(os.path.getsize(out), 10000)

    def test_default_scheme_unchanged(self):
        self.assertEqual(ann.OBS_COLUMNS, ["ann_annotated", "ann_integrity_piece", "ann_integrity_tear",
                                           "ann_tear_distance_px", "ann_integrity_other", "ann_architecture",
                                           "ann_pathology", "ann_niche", "ann_exclude", "ann_exclude_reason"])


if __name__ == "__main__":
    unittest.main()
