"""Crop manifests (2026-12-08): <slide>_handover.csv (file, bytes, sha256) for every crop, whichever route made it.

* utils.extract_regions_from_spec_table (crop cell of notebook 01) writes it in the folder it writes to;
  crops already there get one note per slide and are overwritten; rows of files not written now are removed.
* tools/handover_crops.py checks its copy against the staging manifest, lists and overwrites differing files in
  the final folder (no stop), and stops only when space is short.
"""
import contextlib
import hashlib
import io
import os
import shutil
import sys
import tempfile
import unittest
from collections import namedtuple
from unittest import mock

import numpy as np
import pandas as pd
import tifffile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import handover_crops  # noqa: E402

from phenalizer import extract as ex  # noqa: E402

SLIDE = "20260101_run_TMA1_Scan1.er"


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def write(path, data):
    with open(path, "wb") as f:
        f.write(data)


class Manifest(unittest.TestCase):
    def test_round_trip(self):
        with tempfile.TemporaryDirectory() as d:
            write(os.path.join(d, "b.tif"), b"bb")
            write(os.path.join(d, "a.tif"), b"a")
            self.assertIsNone(ex.read_manifest(d, SLIDE))
            path = ex.write_manifest(d, SLIDE, [ex.manifest_row(d, "b.tif"), ex.manifest_row(d, "a.tif")])
            self.assertEqual(path, os.path.join(d, f"{SLIDE}_handover.csv"))
            self.assertEqual(list(pd.read_csv(path).columns), ["file", "bytes", "sha256"])
            self.assertEqual(ex.read_manifest(d, SLIDE),
                             {"a.tif": (1, sha(os.path.join(d, "a.tif"))), "b.tif": (2, sha(os.path.join(d, "b.tif")))})
            self.assertEqual(pd.read_csv(path)["file"].tolist(), ["a.tif", "b.tif"])   # sorted
            ex.write_manifest(d, SLIDE, [])
            self.assertEqual(ex.read_manifest(d, SLIDE), {})


class Handover(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.stage = os.path.join(self.tmp.name, "stage")
        self.final = os.path.join(self.tmp.name, "final")
        os.makedirs(self.stage)
        rng = np.random.default_rng(0)
        self.data = {f"{SLIDE}_reg001.tif": rng.bytes(3000), f"{SLIDE}_reg002.tif": rng.bytes(2000),
                     f"{SLIDE}_region_offsets.csv": b"region,x,y\n1,0,0\n"}
        for f, b in self.data.items():
            write(os.path.join(self.stage, f), b)
        write(os.path.join(self.stage, "20260102_other_TMA2_Scan1.er_reg001.tif"), b"other slide")
        # the staging manifest of notebook 01: region TIFFs only
        ex.write_manifest(self.stage, SLIDE, [ex.manifest_row(self.stage, f) for f in self.data if f.endswith(".tif")])

    def tearDown(self):
        self.tmp.cleanup()

    def run_tool(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = handover_crops.main(["--staging", self.stage, "--final", self.final, "--slide", SLIDE, *extra])
        return rc, out.getvalue()

    def test_copy_and_manifest(self):
        rc, out = self.run_tool()
        self.assertEqual(rc, 0, out)
        self.assertIn("staging manifest: 2 files", out)
        self.assertNotIn("WARNING", out)
        self.assertEqual(sorted(os.listdir(self.final)), sorted(list(self.data) + [f"{SLIDE}_handover.csv"]))
        for f, b in self.data.items():
            with open(os.path.join(self.final, f), "rb") as fh:
                self.assertEqual(fh.read(), b)
        got = ex.read_manifest(self.final, SLIDE)        # every handed-over file, same format
        self.assertEqual(set(got), set(self.data))
        self.assertEqual(got[f"{SLIDE}_reg001.tif"], ex.read_manifest(self.stage, SLIDE)[f"{SLIDE}_reg001.tif"])

    def test_without_staging_manifest(self):
        os.remove(ex.manifest_path(self.stage, SLIDE))
        rc, out = self.run_tool()
        self.assertEqual(rc, 0, out)
        self.assertIn("checked against the staging files only", out)
        self.assertEqual(set(ex.read_manifest(self.final, SLIDE)), set(self.data))

    def test_changed_after_extraction_warns_and_copies(self):
        f = f"{SLIDE}_reg002.tif"
        with open(os.path.join(self.stage, f), "r+b") as fh:          # same size, other bytes
            fh.write(b"\0" * 8)
        os.remove(os.path.join(self.stage, f"{SLIDE}_reg001.tif"))    # listed, but gone
        rc, out = self.run_tool()
        self.assertEqual(rc, 0, out)
        self.assertIn(f"WARNING: {f}: sha256 differs from the staging manifest", out)
        self.assertIn(f"WARNING: {SLIDE}_reg001.tif: in the staging manifest, but not in the staging folder", out)
        self.assertEqual(sha(os.path.join(self.final, f)), sha(os.path.join(self.stage, f)))   # copied anyway

    def test_existing_files_listed_and_overwritten(self):
        os.makedirs(self.final)
        old = f"{SLIDE}_reg001.tif"
        write(os.path.join(self.final, old), b"old crop, old numbering")
        write(os.path.join(self.final, f"{SLIDE}_reg002.tif"), self.data[f"{SLIDE}_reg002.tif"])   # identical
        write(os.path.join(self.final, f"{SLIDE}_reg099.tif"), b"not in staging")
        os.utime(os.path.join(self.final, f"{SLIDE}_reg002.tif"), (1, 1))
        rc, out = self.run_tool("--dry-run")
        self.assertEqual(rc, 0, out)
        self.assertIn(f"would overwrite {old}", out)
        with open(os.path.join(self.final, old), "rb") as fh:
            self.assertEqual(fh.read(), b"old crop, old numbering")                  # dry run: nothing changed
        rc, out = self.run_tool()
        self.assertEqual(rc, 0, out)
        self.assertIn("1 file(s) of this slide in", out)
        self.assertIn("differ from the staging files, overwriting:", out)
        self.assertIn(f"left as they are:\n    {SLIDE}_reg099.tif", out)
        with open(os.path.join(self.final, old), "rb") as fh:
            self.assertEqual(fh.read(), self.data[old])
        self.assertEqual(os.stat(os.path.join(self.final, f"{SLIDE}_reg002.tif")).st_mtime, 1)   # not copied again
        self.assertTrue(os.path.exists(os.path.join(self.final, f"{SLIDE}_reg099.tif")))
        self.assertNotIn(f"{SLIDE}_reg099.tif", ex.read_manifest(self.final, SLIDE))

    def test_remove_stale(self):
        os.makedirs(self.final)
        stale = [f"{SLIDE}_reg021.tif", f"{SLIDE}_corrupt_tiles.csv"]     # old run: a region the new spec leaves out
        for f in stale:
            write(os.path.join(self.final, f), b"old run")
        other = "20260102_other_TMA2_Scan1.er_reg021.tif"                  # another slide: never touched
        write(os.path.join(self.final, other), b"other slide")
        rc, out = self.run_tool()                                         # without the option: kept, hint printed
        self.assertEqual(rc, 0, out)
        self.assertIn("not in the staging folder, left as they are:", out)
        self.assertIn("--remove-stale deletes them after the copy", out)
        self.assertTrue(all(os.path.exists(os.path.join(self.final, f)) for f in stale))
        rc, out = self.run_tool("--remove-stale", "--dry-run")
        self.assertEqual(rc, 0, out)
        self.assertIn("removed after the copy (--remove-stale)", out)
        for f in stale:
            self.assertIn(f"would remove {f}", out)
            self.assertTrue(os.path.exists(os.path.join(self.final, f)))   # dry run: nothing removed
        rc, out = self.run_tool("--remove-stale")
        self.assertEqual(rc, 0, out)
        for f in stale:
            self.assertIn(f"removed stale {f}", out)
        self.assertEqual(sorted(os.listdir(self.final)),
                         sorted(list(self.data) + [f"{SLIDE}_handover.csv", other]))
        self.assertLess(out.index("all 3 files verified"), out.index("removed stale"))   # only after the copy

    def test_remove_stale_not_after_a_failed_copy(self):
        os.makedirs(self.final)
        write(os.path.join(self.final, f"{SLIDE}_reg021.tif"), b"old run")
        with mock.patch.object(handover_crops.ex, "sha256_file", side_effect=lambda p: p):   # every copy "differs"
            with self.assertRaises(SystemExit), contextlib.redirect_stdout(io.StringIO()):
                handover_crops.main(["--staging", self.stage, "--final", self.final, "--slide", SLIDE,
                                     "--remove-stale"])
        self.assertTrue(os.path.exists(os.path.join(self.final, f"{SLIDE}_reg021.tif")))

    def test_space_stop(self):
        Usage = namedtuple("Usage", "total used free")
        with mock.patch.object(handover_crops.shutil, "disk_usage", return_value=Usage(10, 10, 100)):
            with self.assertRaises(SystemExit) as cm, contextlib.redirect_stdout(io.StringIO()):
                handover_crops.main(["--staging", self.stage, "--final", self.final, "--slide", SLIDE])
        self.assertIn("not enough free space", str(cm.exception))
        self.assertEqual(os.listdir(self.final), [])

    def test_delete_staging(self):
        rc, out = self.run_tool("--delete-staging")
        self.assertEqual(rc, 0, out)
        self.assertEqual(os.listdir(self.stage), ["20260102_other_TMA2_Scan1.er_reg001.tif"])


class CropCell(unittest.TestCase):
    """extract_regions_from_spec_table on a small synthetic qptiff (3 pages, 2 regions)."""

    @classmethod
    def setUpClass(cls):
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
        d = self.tmp.name
        self.qptiff = os.path.join(d, f"{SLIDE}.qptiff")
        rng = np.random.default_rng(1)
        self.pages = rng.integers(0, 60000, (3, 64, 96), dtype=np.uint16)
        with tifffile.TiffWriter(self.qptiff) as w:
            for p in self.pages:
                w.write(p, photometric="minisblack")
        # downscaled tissueframe (factor 8): region 1 at y 1-2, x 1-3; region 2 at y 5-6, x 8-10
        rows = [(y, x, 1) for y in (1, 2) for x in (1, 2, 3)] + [(y, x, 2) for y in (5, 6) for x in (8, 9, 10)]
        self.frames = {0: pd.DataFrame(rows, columns=["y", "x", "region1"])}
        self.out = os.path.join(d, "01_tissue_extract")
        os.makedirs(self.out)

    def tearDown(self):
        self.tmp.cleanup()

    def crop(self, spec, out=None):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            self.utils.extract_regions_from_spec_table(
                file_path=[self.qptiff], tissueframes_sorted_by_idx=self.frames, tissue_extract_dir_01=out or self.out,
                region_spec_table=pd.DataFrame({"idx": [0], "region_spec": [spec]}), padding=2, downscale_factor=8,
                reader="tiles")
        return buf.getvalue()

    def test_manifest_overwrite_note_and_removed_rows(self):
        out = self.crop("1-2")
        tifs = [f"{SLIDE}_reg001.tif", f"{SLIDE}_reg002.tif"]
        self.assertNotIn("already there", out)
        m = ex.read_manifest(self.out, SLIDE)
        self.assertEqual(sorted(m), tifs)
        for f in tifs:
            p = os.path.join(self.out, f)
            self.assertEqual(m[f], (os.path.getsize(p), sha(p)))
        # region 1 = rows 1*8-2 .. 2*8+2, columns 1*8-2 .. 3*8+2 of every page (factor 8, padding 2)
        np.testing.assert_array_equal(tifffile.imread(os.path.join(self.out, tifs[0])), self.pages[:, 6:18, 6:26])
        before = {f: sha(os.path.join(self.out, f)) for f in tifs}

        out = self.crop("1-2")                                    # again: one note, same crops
        self.assertEqual(out.count("already there"), 1)
        self.assertIn(f"{SLIDE}: 2 files already there, overwriting", out)
        self.assertEqual({f: sha(os.path.join(self.out, f)) for f in tifs}, before)

        out = self.crop("2")                                      # fewer regions: the row of reg001 goes
        self.assertIn("1 row(s) of an earlier run removed", out)
        self.assertEqual(sorted(ex.read_manifest(self.out, SLIDE)), [f"{SLIDE}_reg002.tif"])

    def test_same_in_any_folder(self):
        # with extract_stage_path notebook 01 passes the staging folder: same files, same manifest
        stage = os.path.join(self.tmp.name, "stage")
        os.makedirs(stage)
        self.crop("1-2")
        self.crop("1-2", out=stage)
        self.assertEqual(ex.read_manifest(stage, SLIDE), ex.read_manifest(self.out, SLIDE))
        # and the handover accepts it without warnings
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            handover_crops.main(["--staging", stage, "--final", os.path.join(self.tmp.name, "final"), "--slide", SLIDE])
        self.assertIn("staging manifest: 2 files", buf.getvalue())
        self.assertNotIn("WARNING", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
