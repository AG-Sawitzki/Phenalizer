"""Crops and their manifest (2026-12-10): <slide>_handover.csv = the current crops of a slide and how they were made.

Three crop runs of one fake slide with 45 / 42 / 44 regions:

* the crop cell (utils.extract_regions_from_spec_table) renames the files of regions it no longer writes (region
  TIFF and its per-region files) to <name>.stale, in place; a region written again removes its own .stale; other
  slides and the slide's own files are never touched; the manifest has the record columns;
* segstate: a .tif of a slide with a manifest that is not listed in it is "stale" (never segmented, listed by the
  runner's list and status); a slide without a manifest: as before;
* tools/handover_crops.py never copies .stale files, lists .stale files of the final folder with the others, and
  carries the record columns over unchanged (plus handed_over_at).

    PYTHONPATH=. python -m unittest discover -s tests -p test_crop_stale.py
"""
import contextlib
import importlib.util
import io
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest

import numpy as np
import pandas as pd
import tifffile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
_BOOT = tempfile.TemporaryDirectory()          # phenalizer.settings / directories load files on import
with open(os.path.join(_BOOT.name, "settings.yaml"), "w") as _f:
    _f.write("project: {}\n")
with open(os.path.join(_BOOT.name, "config.yaml"), "w") as _f:
    _f.write(f"root_path: {_BOOT.name}/root\ndata_path: {_BOOT.name}/data\n")
os.environ.setdefault("PHENALIZER_SETTINGS", os.path.join(_BOOT.name, "settings.yaml"))
os.environ.setdefault("PHENALIZER_CONFIG", os.path.join(_BOOT.name, "config.yaml"))
sys.path.insert(0, os.path.join(REPO, "tools"))
import handover_crops  # noqa: E402

with contextlib.redirect_stdout(io.StringIO()):
    from phenalizer.settings import Settings  # noqa: E402
from phenalizer import extract as ex  # noqa: E402
from phenalizer import segstate as ss  # noqa: E402

SLIDE = "20261210_FAKE_TMA9_Scan1.er"
QPTIFF = SLIDE + ".qptiff"
OTHER = "20261210_FAKE_TMA8_Scan1.er"
F = 4                       # downscale factor of the fake tissueframe
PAD = 1
ROWS, COLS = 5, 9           # 45 regions, 2 x 2 downscaled px each, 4 px apart


def tif(n):
    return f"{SLIDE}_reg{n:03d}.tif"


SETTINGS = textwrap.dedent("""\
    tissue_extraction:
      channels: [DAPI, CD45]
      sigma: 3
      normalise: glass
      padding: {pad}
      slides:
        {qptiff}:
          lower_cutoff: 0.05
          upper_cutoff: 0.4
          regions: "{regions}"
    segmentation:
      nuclei_channel: DAPI
      active: mesmer_v1
      versions:
        mesmer_v1:
          global_threshold: [0.90, 0.999]
          membrane: {{E-cadherin: [90, 99.7, 1.0], CD45: [85, 99.5, 0.5]}}
    """)


def _runner():
    spec = importlib.util.spec_from_file_location("segment_regions", os.path.join(REPO, "tools", "segment_regions.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class ThreeRuns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                from phenalizer import utils
        except ImportError as e:                                 # pragma: no cover
            raise unittest.SkipTest(f"phenalizer.utils needs spacec: {e}")
        cls.utils = utils

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.data = os.path.join(d, "data")
        self.out = os.path.join(d, "01_tissue_extract")
        self.seg = os.path.join(d, "02_segmentation")
        self.pickles = os.path.join(self.seg, "04_Mesmer_segmentation_results")
        for p in (self.data, self.out, self.pickles):
            os.makedirs(p)
        self.qptiff = os.path.join(self.data, QPTIFF)
        rng = np.random.default_rng(3)
        pages = rng.integers(0, 60000, (3, ROWS * 4 * F, COLS * 4 * F), dtype=np.uint16)
        with tifffile.TiffWriter(self.qptiff) as w:
            for p in pages:
                w.write(p, photometric="minisblack")
        with open(os.path.join(self.data, SLIDE + "_channelnames.txt"), "w") as f:
            f.write("DAPI\nCD45\nE-cadherin\n")
        rows = []
        for i in range(ROWS * COLS):                             # region i+1, numbered row by row
            r, c = divmod(i, COLS)
            rows += [(4 * r + 1 + dy, 4 * c + 1 + dx, i + 1) for dy in (0, 1) for dx in (0, 1)]
        self.frames = {0: pd.DataFrame(rows, columns=["y", "x", "region1"])}
        self.settings_path = os.path.join(d, "settings.yaml")
        # files that must never be touched: another slide's region, the slide's own files
        self.untouched = {f"{OTHER}_reg043.tif": b"other slide", f"{SLIDE}_region_map.png": b"map",
                          f"{SLIDE}_region_offsets.csv": b"region,x,y,w,h\n"}
        for f, b in self.untouched.items():
            with open(os.path.join(self.out, f), "wb") as fh:
                fh.write(b)

    def tearDown(self):
        self.tmp.cleanup()

    def crop(self, regions):
        """The crop cell as notebook 01 runs it: settings.yaml -> slide tables -> record -> crops."""
        with open(self.settings_path, "w") as f:
            f.write(SETTINGS.format(pad=PAD, qptiff=QPTIFF, regions=regions))
        s = Settings(self.settings_path)
        with contextlib.redirect_stdout(io.StringIO()):
            cut, spec = s.slide_tables([self.qptiff])
        scaling = {QPTIFF: {"normalise": "glass", "glass": 12.5, "anchor": 340.25}}
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            self.utils.extract_regions_from_spec_table(
                file_path=[self.qptiff], tissueframes_sorted_by_idx=self.frames, tissue_extract_dir_01=self.out,
                region_spec_table=spec, padding=PAD, downscale_factor=F, reader="tiles",
                record=ex.crop_record(s, [self.qptiff], cut, scaling))
        return buf.getvalue(), s

    def files(self):
        return sorted(os.listdir(self.out))

    def ctx(self, s):
        return ss.Context(s, self.seg, self.pickles, self.out, self.data, self.tmp.name)

    def check_untouched(self):
        for f, b in self.untouched.items():
            with open(os.path.join(self.out, f), "rb") as fh:
                self.assertEqual(fh.read(), b, f)

    def test_three_runs(self):
        # ---- run 1: 45 regions
        out, s = self.crop("1-45")
        self.assertNotIn(".stale", out)
        m = pd.read_csv(ex.manifest_path(self.out, SLIDE), dtype=str, keep_default_na=False)
        self.assertEqual(list(m.columns), ex.MANIFEST_COLUMNS + ex.RECORD_COLUMNS)
        self.assertEqual(m.file.tolist(), [tif(n) for n in range(1, 46)])
        r = m.set_index("file").loc[tif(11)]                    # region 11 = row 1, column 1
        self.assertEqual((r.region_id, r.y0, r.x0, r.h, r.w), ("11", str(5 * F - PAD), str(5 * F - PAD),
                                                                str(F + 2 * PAD), str(F + 2 * PAD)))
        self.assertEqual(tifffile.imread(os.path.join(self.out, tif(11))).shape, (3, F + 2 * PAD, F + 2 * PAD))
        one = {"normalise": "glass", "lower_cutoff": "0.05", "upper_cutoff": "0.4", "sigma": "3",
               "downscale_factor": str(F), "padding": str(PAD), "channels": "DAPI,CD45", "regions": "1-45",
               "glass_level": "12.5", "glass_anchor": "340.25", "qptiff": QPTIFF,
               "settings_sha256": ex.sha256_file(self.settings_path)}
        for k, v in one.items():
            self.assertEqual(set(m[k]), {v}, k)                 # per slide: the same value on every row
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True)
        self.assertEqual(set(m.code_commit), {head.stdout.strip() if head.returncode == 0 else "unknown"})
        self.assertEqual(m.written_at.nunique(), 1)
        self.assertEqual(ex.read_manifest(self.out, SLIDE)[tif(1)][0], os.path.getsize(os.path.join(self.out, tif(1))))
        # per-region files of later tools next to the crops
        for n in (43, 44):
            with open(os.path.join(self.out, f"{SLIDE}_reg{n:03d}.display.json"), "w") as fh:
                fh.write("{}")
        self.check_untouched()

        # ---- run 2: 42 regions -> 43, 44, 45 (and the per-region files of 43, 44) become .stale
        out, s = self.crop("1-42")
        stale2 = sorted([tif(n) + ".stale" for n in (43, 44, 45)]
                        + [f"{SLIDE}_reg{n:03d}.display.json.stale" for n in (43, 44)])
        self.assertEqual(out.count("renamed to .stale"), 1)      # one note per slide
        for f in stale2:
            self.assertIn(f, out)
        self.assertEqual([f for f in self.files() if f.endswith(".stale")], stale2)
        self.assertEqual(sorted(ex.read_manifest(self.out, SLIDE)), [tif(n) for n in range(1, 43)])
        self.assertFalse(any(os.path.exists(os.path.join(self.out, tif(n))) for n in (43, 44, 45)))
        self.check_untouched()

        # segstate after run 2: only the 42 manifest crops are regions; an old .tif put back by hand is stale
        shutil.copyfile(os.path.join(self.out, tif(45) + ".stale"), os.path.join(self.out, tif(45)))
        ctx = self.ctx(s)
        self.assertEqual(ss.stale_reason(ctx.crops, tif(45)), f"not in {SLIDE}_handover.csv")
        self.assertIsNone(ss.stale_reason(ctx.crops, tif(42)))
        st = ss.region_status(ctx, tif(45), "mesmer_v1")
        self.assertEqual((st.state, st.reasons), (ss.STALE, [f"not in {SLIDE}_handover.csv"]))
        self.assertEqual(ss.region_status(ctx, tif(42), "mesmer_v1").state, ss.TODO)
        called = []
        res, _ = ss.run_region(ctx, tif(45), "mesmer_v1", lambda *a: called.append(a), runner="test", force=True)
        self.assertEqual((res, called), ("stale", []))           # never segmented, not even with force
        rn = _runner()
        lst, lst_all = os.path.join(self.tmp.name, "todo.txt"), os.path.join(self.tmp.name, "all.txt")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            df = rn.list_regions(ctx, lst, todo=True, out_all=lst_all)
        self.assertIn("stale, never segmented (1)", buf.getvalue())
        self.assertEqual(df.set_index("region").loc[tif(45)[:-4], "state"], ss.STALE)
        self.assertNotIn(tif(45), open(lst).read().split())     # never in the list that is segmented
        self.assertEqual(len(open(lst).read().split()), 42)
        self.assertIn(tif(45), open(lst_all).read().split())     # status lists it
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            sdf, _ = rn.status(ctx, lst_all)
        self.assertEqual(sdf.set_index("region").loc[tif(45)[:-4], "state"], ss.STALE)
        self.assertIn("stale, never segmented (1)", buf.getvalue())
        self.assertEqual(int((sdf.state == ss.TODO).sum()), 42)
        live, stale = ss.split_stale(self.out, sorted(f for f in self.files() if f.endswith(".tif")))
        self.assertEqual([x.key for x in stale], [tif(45)[:-4]])
        self.assertNotIn(f"{OTHER}_reg043.tif", [x.key + ".tif" for x in stale])   # no manifest: as before
        self.assertIn(f"{OTHER}_reg043.tif", live)

        # ---- run 3: 44 regions -> 43, 44 written again (their .stale go), 45 stays stale; the .tif put back by
        # hand is renamed over the older reg045.tif.stale
        with open(os.path.join(self.out, tif(45)), "wb") as fh:
            fh.write(b"put back by hand")
        out, s = self.crop("1-44")
        self.assertEqual([f for f in self.files() if f.endswith(".stale")], [tif(45) + ".stale"])
        with open(os.path.join(self.out, tif(45) + ".stale"), "rb") as fh:
            self.assertEqual(fh.read(), b"put back by hand")    # the older .stale was replaced
        self.assertEqual(sorted(ex.read_manifest(self.out, SLIDE)), [tif(n) for n in range(1, 45)])
        self.assertFalse(os.path.exists(os.path.join(self.out, f"{SLIDE}_reg043.display.json")))   # was renamed
        self.check_untouched()
        ctx = self.ctx(s)
        self.assertEqual(ss.region_status(ctx, tif(44), "mesmer_v1").state, ss.TODO)

        # ---- hand-over: never copies .stale, keeps the record columns, lists .stale files in the final folder
        final = os.path.join(self.tmp.name, "final")
        os.makedirs(final)
        with open(os.path.join(final, tif(45) + ".stale"), "wb") as fh:
            fh.write(b"older stale in final")
        with open(os.path.join(final, tif(45)), "wb") as fh:
            fh.write(b"old crop in final")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = handover_crops.main(["--staging", self.out, "--final", final, "--slide", SLIDE])
        self.assertEqual(rc, 0, buf.getvalue())
        self.assertNotIn("WARNING", buf.getvalue())
        self.assertIn(f"{tif(45)}.stale (.stale)", buf.getvalue())
        self.assertIn(f"    {tif(45)}\n", buf.getvalue())
        copied = [f for f in os.listdir(final) if f.startswith(SLIDE)]
        self.assertFalse([f for f in copied if f.endswith(".stale") and f != tif(45) + ".stale"])
        stage_m = pd.read_csv(ex.manifest_path(self.out, SLIDE), dtype=str, keep_default_na=False).set_index("file")
        final_m = pd.read_csv(ex.manifest_path(final, SLIDE), dtype=str, keep_default_na=False).set_index("file")
        self.assertEqual(list(final_m.columns), ["bytes", "sha256"] + ex.RECORD_COLUMNS + ["handed_over_at"])
        self.assertEqual(final_m.handed_over_at.nunique(), 1)
        pd.testing.assert_frame_equal(final_m.loc[stage_m.index, stage_m.columns], stage_m)   # unchanged
        self.assertEqual(set(final_m.loc[f"{SLIDE}_region_map.png", ex.RECORD_COLUMNS]), {""})
        self.assertNotIn(tif(45), final_m.index)
        self.assertEqual(ss.stale_reason(ss.CropInfo(final), tif(45)), f"not in {SLIDE}_handover.csv")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            handover_crops.main(["--staging", self.out, "--final", final, "--slide", SLIDE, "--remove-stale"])
        self.assertFalse(os.path.exists(os.path.join(final, tif(45))))
        self.assertFalse(os.path.exists(os.path.join(final, tif(45) + ".stale")))

    def test_old_three_column_manifest_readable(self):
        with open(os.path.join(self.out, tif(1)), "wb") as fh:
            fh.write(b"x")
        with open(os.path.join(self.out, tif(2)), "wb") as fh:
            fh.write(b"y")
        pd.DataFrame({"file": [tif(1)], "bytes": [1], "sha256": [ex.sha256_file(os.path.join(self.out, tif(1)))]}
                     ).to_csv(ex.manifest_path(self.out, SLIDE), index=False)
        self.assertEqual(set(ex.read_manifest(self.out, SLIDE)), {tif(1)})
        self.assertEqual(ss.stale_reason(self.out, tif(2)), f"not in {SLIDE}_handover.csv")
        final = os.path.join(self.tmp.name, "final")
        with contextlib.redirect_stdout(io.StringIO()):
            handover_crops.main(["--staging", self.out, "--final", final, "--slide", SLIDE])
        cols = list(pd.read_csv(ex.manifest_path(final, SLIDE)).columns)
        self.assertEqual(cols, ex.MANIFEST_COLUMNS + ["handed_over_at"])


if __name__ == "__main__":
    unittest.main()
