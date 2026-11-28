"""Unit tests for the display ranges in phenalizer.ome (stdlib unittest).

    PYTHONPATH=. python -m unittest tests.test_ome_display -v
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import tifffile

from phenalizer import ome

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class TestDisplayRanges(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = self._tmp.name
        rng = np.random.default_rng(0)
        self.stack = np.stack([rng.integers(0, 1000, (200, 300)),            # uniform 0..999
                               np.full((200, 300), 7),                       # flat channel
                               np.arange(60000).reshape(200, 300) % 4096]).astype(np.uint16)
        self.crop = os.path.join(self.dir, "S_reg001.tif")
        tifffile.imwrite(self.crop, self.stack, photometric="minisblack")

    def tearDown(self):
        self._tmp.cleanup()

    def test_percentiles(self):
        r = ome.channel_display_ranges(self.crop, names=["DAPI", "flat", "ramp"])
        c = r["channels"]
        self.assertEqual([x["name"] for x in c], ["DAPI", "flat", "ramp"])
        self.assertAlmostEqual(c[0]["min"], np.percentile(self.stack[0], 10))
        self.assertAlmostEqual(c[0]["max"], np.percentile(self.stack[0], 99.95))
        self.assertEqual((c[1]["min"], c[1]["max"]), (7.0, 8.0))           # flat: non-empty range
        self.assertEqual((r["low_percentile"], r["high_percentile"]), (10.0, 99.95))

    def test_other_percentiles_and_step(self):
        r = ome.channel_display_ranges(self.crop, low=5, high=99, step=2)
        self.assertAlmostEqual(r["channels"][0]["min"], np.percentile(self.stack[0, ::2, ::2], 5))
        self.assertEqual(r["channels"][2]["name"], "C3")

    def test_name_count_checked(self):
        with self.assertRaises(ome.ConversionError):
            ome.channel_display_ranges(self.crop, names=["DAPI"])

    def test_tool_writes_next_to_ome(self):
        ome_dir = os.path.join(self.dir, "ome")
        os.makedirs(ome_dir)
        # an OME-TIFF stand-in: the tool only needs the file name, the sidecar names and the crop
        open(os.path.join(ome_dir, "S_reg001.ome.tif"), "wb").close()
        with open(os.path.join(ome_dir, "S_reg001.json"), "w") as f:
            json.dump({"channels": ["DAPI", "flat", "ramp"]}, f)
        tool = os.path.join(ROOT, "tools", "display_ranges.py")
        r = subprocess.run([sys.executable, tool, "--ome-dir", ome_dir, "--crops", self.dir, "--workers", "1"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(os.path.join(ome_dir, "S_reg001.display.json")) as f:
            d = json.load(f)
        self.assertEqual(d["unique_region"], "S_reg001")
        self.assertEqual([c["name"] for c in d["channels"]], ["DAPI", "flat", "ramp"])
        r = subprocess.run([sys.executable, tool, "--ome-dir", ome_dir, "--crops", self.dir], capture_output=True, text=True)
        self.assertIn("exist", r.stdout)                                     # not overwritten without --overwrite


if __name__ == "__main__":
    unittest.main()
