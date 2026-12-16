"""HPC region jobs (2026-12-09): extract_regions.sbatch, handover_regions.sbatch, detect_regions.sbatch on a fake project.

The scripts run with plain bash (no SLURM): SLURM_SUBMIT_DIR = a temporary worktree whose projects/fake/ holds
config.hpc.yaml and settings.yaml, ENV_ACTIVATE empty, `python` = this interpreter and `jupyter` a stub that only
records what notebook 01 would have been given. handover_regions.sbatch runs the real tools/handover_crops.py.
Checked: the paths read from the config, the pickup folder, the slide lookup and the generated run files.
"""
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
HPC = os.path.join(REPO, "tools", "hpc")
SLIDE6 = "20260808_run_TMA6_Scan1.er"
SLIDE16 = "20260901_run_TMA16_Scan1.er"

JUPYTER_STUB = """#!/bin/bash
# records what notebook 01 would get; makes the folder the notebook would make
mkdir -p 01_tissue_extract
{ echo "cwd=$PWD"; echo "config=$PHENALIZER_CONFIG"; echo "settings=$PHENALIZER_SETTINGS"; echo "args=$*"; } > "$STUB_LOG"
"""


class RegionJobs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        t = self.tmp
        self.wt = os.path.join(t, "worktree")
        self.data = os.path.join(t, "cephfs2", "qptiff")
        self.scratch = os.path.join(t, "scratch", "fake")
        self.root = os.path.join(t, "work", "fake")
        self.proj = os.path.join(self.wt, "projects", "fake")
        for d in (self.proj, self.data, self.scratch, self.root, os.path.join(t, "bin")):
            os.makedirs(d)
        os.symlink(os.path.join(REPO, "tools"), os.path.join(self.wt, "tools"))
        os.symlink(os.path.join(REPO, "phenalizer"), os.path.join(self.wt, "phenalizer"))
        for stem in (SLIDE6, SLIDE16):
            open(os.path.join(self.data, stem + ".qptiff"), "w").close()
        open(os.path.join(self.data, SLIDE6 + "_channelnames.txt"), "w").write("DAPI\nCD3\n")
        self.write_config()
        settings = {"project": "fake", "tissue_extraction": {"region_preview": True, "metadata_csv": True, "slides": {
            SLIDE6 + ".qptiff": {"cutoff": 10, "regions": "1-3"},
            SLIDE16 + ".qptiff": {"cutoff": 12}}}}
        with open(os.path.join(self.proj, "settings.yaml"), "w") as f:
            yaml.safe_dump(settings, f)
        bin_ = os.path.join(t, "bin")
        os.symlink(sys.executable, os.path.join(bin_, "python"))
        with open(os.path.join(bin_, "jupyter"), "w") as f:
            f.write(JUPYTER_STUB)
        os.chmod(os.path.join(bin_, "jupyter"), 0o755)
        self.stub_log = os.path.join(t, "jupyter.log")
        self.env = dict(os.environ, SLURM_SUBMIT_DIR=self.wt, ENV_ACTIVATE="", STUB_LOG=self.stub_log,
                        PATH=bin_ + os.pathsep + os.environ["PATH"])
        self.env.pop("PHENALIZER_CONFIG", None)
        self.env.pop("PHENALIZER_SETTINGS", None)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write_config(self, **extra):
        conf = {"root_path": self.root, "data_path": self.data, "scratch_path": self.scratch, **extra}
        with open(os.path.join(self.proj, "config.hpc.yaml"), "w") as f:
            yaml.safe_dump(conf, f)

    def run_script(self, script, *args):
        return subprocess.run(["bash", os.path.join(HPC, script), *args], cwd=self.wt, env=self.env,
                              capture_output=True, text=True)

    def stub(self):
        with open(self.stub_log) as f:
            return dict(line.rstrip("\n").split("=", 1) for line in f)

    # extract_regions.sbatch
    def test_extract_default_pickup(self):
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        stage = os.path.join(self.scratch, "01_tissue_extract_staging")
        run = os.path.join(self.scratch, "01_extract_runs", "TMA6")
        self.assertIn(f"pickup folder: {stage}\n", r.stdout)
        self.assertIn(f"run files: {run}\n", r.stdout)
        self.assertIn(f"slide: {os.path.join(self.data, SLIDE6)}.qptiff\n", r.stdout)   # not TMA16
        self.assertTrue(os.path.isdir(stage))
        conf = yaml.safe_load(open(os.path.join(run, "config.yaml")))
        self.assertEqual(conf, {"root_path": run, "data_path": os.path.join(run, "qptiff"),
                                "extract_stage_path": stage})
        self.assertNotIn("scratch_path", conf)
        settings = yaml.safe_load(open(os.path.join(run, "settings.yaml")))
        self.assertEqual(list(settings["tissue_extraction"]["slides"]), [SLIDE6 + ".qptiff"])
        # the project has metadata_csv: true, the job switches it off
        self.assertIs(settings["tissue_extraction"]["metadata_csv"], False)
        self.assertIn("metadata.csv: not written by this job", r.stdout)
        self.assertEqual(sorted(os.listdir(os.path.join(run, "qptiff"))),
                         sorted([SLIDE6 + "_channelnames.txt", SLIDE6 + ".qptiff"]))
        s = self.stub()
        self.assertEqual(s["config"], os.path.join(run, "config.yaml"))
        self.assertEqual(s["settings"], os.path.join(run, "settings.yaml"))
        self.assertEqual(s["cwd"], run)
        self.assertIn(os.path.join(self.wt, "notebooks", "01_tissue_extractor.ipynb"), s["args"])
        # the project's own files are unchanged
        self.assertEqual(yaml.safe_load(open(os.path.join(self.proj, "config.hpc.yaml")))["scratch_path"],
                         self.scratch)

    def test_extract_stage_path_from_config_and_full_stem(self):
        stage = os.path.join(self.tmp, "pickup")
        self.write_config(extract_stage_path=stage)
        r = self.run_script("extract_regions.sbatch", "fake", SLIDE6)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"pickup folder: {stage}\n", r.stdout)
        run = os.path.join(self.scratch, "01_extract_runs", SLIDE6)
        self.assertEqual(yaml.safe_load(open(os.path.join(run, "config.yaml")))["extract_stage_path"], stage)

    def test_extract_overwrite_note(self):
        stage = os.path.join(self.scratch, "01_tissue_extract_staging")
        os.makedirs(stage)
        open(os.path.join(stage, SLIDE6 + "_reg001.tif"), "w").close()
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"{SLIDE6}: 1 files already there, overwriting", r.stdout)

    def test_extract_refusals(self):
        r = self.run_script("extract_regions.sbatch", "fake")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("usage:", r.stdout)
        r = self.run_script("extract_regions.sbatch", "nope", "TMA6")
        self.assertIn("ERROR: no", r.stdout)
        r = self.run_script("extract_regions.sbatch", "fake", "TMA7")
        self.assertIn("ERROR: 0 qptiffs match *_TMA7_*.qptiff", r.stdout)
        open(os.path.join(self.data, "20260902_rerun_TMA6_Scan1.er.qptiff"), "w").close()
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertIn("ERROR: 2 qptiffs match", r.stdout)
        r = self.run_script("extract_regions.sbatch", "fake", "TMA16")   # no channel file
        self.assertIn("_channelnames.txt (write it with notebook 00", r.stdout)
        open(os.path.join(self.data, SLIDE16 + "_channelnames.txt"), "w").close()
        r = self.run_script("extract_regions.sbatch", "fake", "TMA16")   # no regions
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("has no regions", r.stdout + r.stderr)
        self.assertFalse(os.path.exists(self.stub_log))
        self.write_config(scratch_path=None)
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertIn("ERROR: no scratch_path", r.stdout)

    # config key results_path (old name scratch_path)
    OLD_KEY = "[phenalizer] config key scratch_path is now results_path (old name still read)\n"
    BOTH = "[phenalizer] config has results_path and scratch_path (old name): results_path is used\n"
    STOP = "set extract_stage_path (the pickup folder on scratch); results_path is not used for crops"

    def test_old_key_note(self):
        stage = os.path.join(self.scratch, "01_tissue_extract_staging")
        self.stage_files(stage)
        for args in (("extract_regions.sbatch", "fake", "TMA6"), ("detect_regions.sbatch", "fake"),
                     ("handover_regions.sbatch", "fake", "TMA6", "--dry-run")):
            r = self.run_script(*args)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertEqual(r.stdout.count(self.OLD_KEY), 1, args)

    def test_results_path_with_stage_path(self):
        results, stage = os.path.join(self.tmp, "work", "results"), os.path.join(self.tmp, "pickup")
        self.write_config(scratch_path=None, results_path=results, extract_stage_path=stage)
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        run = os.path.join(results, "01_extract_runs", "TMA6")
        self.assertIn(f"pickup folder: {stage}\n", r.stdout)
        self.assertIn(f"run files: {run}\n", r.stdout)
        self.assertNotIn("[phenalizer]", r.stdout)
        self.assertEqual(yaml.safe_load(open(os.path.join(run, "config.yaml"))),
                         {"root_path": run, "data_path": os.path.join(run, "qptiff"), "extract_stage_path": stage})
        self.stage_files(stage)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"pickup folder: {stage}\n", r.stdout)
        self.assertIn(f"final folder: {os.path.join(self.data, '01_tissue_extract')}\n", r.stdout)
        self.assertEqual(os.listdir(self.scratch), [])

    def test_results_path_without_stage_path(self):
        results = os.path.join(self.tmp, "work", "results")
        self.write_config(scratch_path=None, results_path=results)
        for args in (("extract_regions.sbatch", "fake", "TMA6"), ("handover_regions.sbatch", "fake", "TMA6")):
            r = self.run_script(*args)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn(self.STOP, r.stdout)
        self.assertFalse(os.path.exists(results))          # stopped before doing anything
        self.assertFalse(os.path.exists(self.stub_log))
        self.assertFalse(os.path.exists(os.path.join(self.data, "01_tissue_extract")))
        # detection writes no crops: it needs no pickup folder
        r = self.run_script("detect_regions.sbatch", "fake")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"run files: {os.path.join(results, '01_extract_runs', 'detect')}\n", r.stdout)
        # --staging names the folder
        stage = os.path.join(self.tmp, "pickup")
        self.stage_files(stage)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run", "--staging", stage)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_both_keys(self):
        results = os.path.join(self.tmp, "work", "results")
        self.write_config(results_path=results)
        r = self.run_script("extract_regions.sbatch", "fake", "TMA6")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(r.stdout.count(self.BOTH), 1)
        self.assertNotIn(self.OLD_KEY, r.stdout)
        self.assertIn(f"run files: {os.path.join(results, '01_extract_runs', 'TMA6')}\n", r.stdout)
        self.assertIn(f"pickup folder: {os.path.join(self.scratch, '01_tissue_extract_staging')}\n", r.stdout)

    # handover_regions.sbatch (real tools/handover_crops.py)
    def stage_files(self, stage):
        os.makedirs(stage, exist_ok=True)
        for n in ("_reg001.tif", "_reg002.tif", "_region_offsets.csv"):
            with open(os.path.join(stage, SLIDE6 + n), "wb") as f:
                f.write(os.urandom(64))
        open(os.path.join(stage, SLIDE16 + "_reg001.tif"), "wb").close()   # another slide: not copied

    def test_handover_dry_run_and_copy(self):
        stage = os.path.join(self.scratch, "01_tissue_extract_staging")
        final = os.path.join(self.data, "01_tissue_extract")
        self.stage_files(stage)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"pickup folder: {stage}\n", r.stdout)
        self.assertIn(f"final folder: {final}\n", r.stdout)
        self.assertIn(f"would copy {SLIDE6}_reg001.tif", r.stdout)
        self.assertEqual(glob.glob(os.path.join(final, "*")), [])
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(sorted(os.listdir(final)), sorted(
            [SLIDE6 + n for n in ("_reg001.tif", "_reg002.tif", "_region_offsets.csv", "_handover.csv")]))
        self.assertTrue(os.path.exists(os.path.join(stage, SLIDE6 + "_reg001.tif")))   # kept without --delete-staging
        # an old crop the new extraction does not have: removed with --remove-stale (passed through to the tool)
        stale = os.path.join(final, SLIDE6 + "_reg021.tif")
        open(stale, "wb").close()
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--remove-stale")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"removed stale {SLIDE6}_reg021.tif", r.stdout)
        self.assertFalse(os.path.exists(stale))

    def test_handover_staging_override_and_stage_path(self):
        old_run = os.path.join(self.tmp, "scratch", "extractor_v2", "TMA6", "01_tissue_extract")
        self.stage_files(old_run)
        self.write_config(extract_stage_path=os.path.join(self.tmp, "pickup"))
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run", "--staging", old_run)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"pickup folder: {old_run}\n", r.stdout)
        self.assertIn("would copy", r.stdout)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run")
        self.assertIn(f"pickup folder: {os.path.join(self.tmp, 'pickup')}\n", r.stdout)
        self.assertNotEqual(r.returncode, 0)   # nothing there
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--staging")
        self.assertIn("--staging needs a folder", r.stdout)

    def test_handover_without_scratch_path(self):
        self.write_config(scratch_path=None)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run")
        self.assertIn("neither extract_stage_path nor scratch_path", r.stdout)
        stage = os.path.join(self.tmp, "pickup")
        self.stage_files(stage)
        r = self.run_script("handover_regions.sbatch", "fake", "TMA6", "--dry-run", "--staging", stage)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn(f"final folder: {os.path.join(self.root, '01_tissue_extract')}\n", r.stdout)

    # detect_regions.sbatch
    def test_detect(self):
        r = self.run_script("detect_regions.sbatch", "fake")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        run = os.path.join(self.scratch, "01_extract_runs", "detect")
        self.assertIn(f"skipped (no {SLIDE16}_channelnames.txt", r.stdout)
        settings = yaml.safe_load(open(os.path.join(run, "settings.yaml")))
        self.assertEqual(settings["tissue_extraction"]["slides"], {SLIDE6 + ".qptiff": {"cutoff": 10}})
        self.assertEqual(yaml.safe_load(open(os.path.join(run, "config.yaml"))),
                         {"root_path": run, "data_path": os.path.join(run, "qptiff")})
        self.assertEqual(self.stub()["config"], os.path.join(run, "config.yaml"))


class Syntax(unittest.TestCase):
    def test_bash_n(self):
        scripts = sorted(glob.glob(os.path.join(HPC, "*.sbatch")) + glob.glob(os.path.join(REPO, "tools", "**", "*.sh"),
                                                                              recursive=True))
        self.assertGreater(len(scripts), 5)
        for s in scripts:
            r = subprocess.run(["bash", "-n", s], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"{s}: {r.stderr}")


if __name__ == "__main__":
    unittest.main()
