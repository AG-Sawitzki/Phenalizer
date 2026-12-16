"""phenalizer/directories.py: config key results_path, its old name scratch_path, and the folder layouts.

directories.py reads the config and creates folders on import, so every case runs in its own python process.
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAMES = ("root_path", "data_path", "results_path", "scratch_path", "tissue_extract_dir_01", "tissue_extract_write_dir_01",
         "segmentation_dir_02", "preprocessing_dir_03", "clustering_dir_04", "output_dir", "pickle_dir")
CODE = ("import json, runpy, sys; d = runpy.run_path(sys.argv[1]); "
        "print(json.dumps({n: None if d[n] is None else str(d[n]) for n in sys.argv[2:]}))")
OLD_KEY = "[phenalizer] config key scratch_path is now results_path (old name still read)"
BOTH = "[phenalizer] config has results_path and scratch_path (old name): results_path is used"


class Directories(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name

    def p(self, *parts):
        return os.path.join(self.tmp, *parts)

    def load(self, **keys):
        """(paths, printed lines) for a config with root_path, data_path and ``keys`` (folder names)."""
        conf = {k: self.p(v) for k, v in {"root_path": "root", "data_path": "data", **keys}.items()}
        with open(self.p("config.yaml"), "w") as f:
            yaml.safe_dump(conf, f)
        r = subprocess.run([sys.executable, "-c", CODE, os.path.join(REPO, "phenalizer", "directories.py"), *NAMES],
                           env=dict(os.environ, PHENALIZER_CONFIG=self.p("config.yaml")), capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        *lines, last = r.stdout.splitlines()
        return json.loads(last), lines[1:]                  # without "using config"

    def check_results(self, d, base):
        self.assertEqual(d["results_path"], self.p(base))
        self.assertEqual(d["scratch_path"], self.p(base))   # alias
        self.assertEqual(d["tissue_extract_dir_01"], self.p("data", "01_tissue_extract"))
        self.assertEqual(d["segmentation_dir_02"], self.p(base, "02_segmentation"))
        self.assertEqual(d["preprocessing_dir_03"], self.p(base, "03_preprocessing"))
        self.assertEqual(d["clustering_dir_04"], self.p(base, "04_clustering"))
        self.assertEqual(d["output_dir"], self.p(base, "output"))
        self.assertEqual(d["pickle_dir"], self.p(base, "02_segmentation", "04_Mesmer_segmentation_results"))
        self.assertTrue(os.path.isdir(d["pickle_dir"]))
        self.assertFalse(os.path.exists(self.p(base, "04_Mesmer_segmentation_results")))   # the old place

    def test_results_path(self):
        d, lines = self.load(results_path="results", extract_stage_path="pickup")
        self.check_results(d, "results")
        self.assertEqual(d["tissue_extract_write_dir_01"], self.p("pickup"))
        self.assertEqual(lines, [])

    def test_old_key(self):
        d, lines = self.load(scratch_path="scratch")
        self.check_results(d, "scratch")
        self.assertEqual(d["tissue_extract_write_dir_01"], d["tissue_extract_dir_01"])
        self.assertEqual(lines, [OLD_KEY])

    def test_both_keys(self):
        d, lines = self.load(results_path="results", scratch_path="scratch")
        self.check_results(d, "results")
        self.assertEqual(lines, [BOTH])
        self.assertFalse(os.path.exists(self.p("scratch")))

    def test_local_layout(self):
        d, lines = self.load()
        self.assertIsNone(d["results_path"])
        self.assertIsNone(d["scratch_path"])
        self.assertEqual(d["tissue_extract_dir_01"], self.p("root", "01_tissue_extract"))
        self.assertEqual(d["segmentation_dir_02"], self.p("root", "02_segmentation"))
        self.assertEqual(d["pickle_dir"], self.p("root", "02_segmentation", "04_Mesmer_segmentation_results"))
        self.assertEqual(lines, [])


if __name__ == "__main__":
    unittest.main()
