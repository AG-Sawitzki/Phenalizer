"""Tests for phenalizer.channels (per-slide channel names) on synthetic qptiff-like files.

    PYTHONPATH=. python -m unittest discover -s tests -t tests -p test_channels.py
"""
import os
import tempfile
import unittest

import numpy as np
import tifffile

from phenalizer import channels


def desc(image_type, biomarker=None):
    b = f"<Biomarker>{biomarker}</Biomarker>" if biomarker is not None else ""
    return (f'<?xml version="1.0" encoding="utf-16"?><PerkinElmer-QPI-ImageDescription>'
            f"<ImageType>{image_type}</ImageType><Name>Cy5</Name>{b}</PerkinElmer-QPI-ImageDescription>")


def fake_qptiff(path, names, reduced=True, extra=()):
    """Full-resolution pages with these names, then a reduced level and a thumbnail (as in a qptiff)."""
    a = np.zeros((8, 8), np.uint16)
    with tifffile.TiffWriter(path) as w:
        for n in names:
            w.write(a, description=desc("FullResolution", n), metadata=None)
        if reduced:
            for n in names:
                w.write(a[:4, :4], description=desc("ReducedResolution", n), metadata=None)
        w.write(np.zeros((4, 4, 3), np.uint8), description=desc("Thumbnail"), metadata=None, photometric="rgb")
        for d in extra:
            w.write(a, description=d, metadata=None)


class ChannelsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.common = ["DAPI", "CD161", "TFF2", "Caveolin"]
        self.moved = ["DAPI", "Caveolin", "CD161", "TFF2"]          # one cycle earlier, as TMA1/TMA2

    def tearDown(self):
        self.tmp.cleanup()

    def q(self, stem, names, **kw):
        p = os.path.join(self.d, stem + ".qptiff")
        fake_qptiff(p, names, **kw)
        return p

    def test_full_resolution_pages_only_in_order(self):
        p = self.q("S_TMA1_Scan1.er", self.moved, extra=["not xml"])
        self.assertEqual(channels.page_channel_names(p), self.moved)

    def test_duplicate_and_missing_names_stop(self):
        with self.assertRaises(channels.ChannelNameError):
            channels.page_channel_names(self.q("dup", ["DAPI", "CD 8", "cd8"], reduced=False))
        p = os.path.join(self.d, "nobio.qptiff")
        a = np.zeros((8, 8), np.uint16)
        with tifffile.TiffWriter(p) as w:
            w.write(a, description=desc("FullResolution", "DAPI"), metadata=None)
            w.write(a, description=desc("FullResolution"), metadata=None)
        with self.assertRaises(channels.ChannelNameError):
            channels.page_channel_names(p)
        p = os.path.join(self.d, "plain.qptiff")
        tifffile.imwrite(p, np.zeros((8, 8), np.uint16))
        with self.assertRaises(channels.ChannelNameError):
            channels.page_channel_names(p)

    def test_file_name_and_content(self):
        p = self.q("20261001_Final run_TMA10_Scan1.er", self.common)      # space in the stem
        path, names, status = channels.write_slide_channelnames(p)
        self.assertEqual(os.path.basename(path), "20261001_Final run_TMA10_Scan1.er_channelnames.txt")
        self.assertEqual(status, "written")
        with open(path, encoding="utf-8") as f:
            self.assertEqual(f.read(), "DAPI\nCD161\nTFF2\nCaveolin\n")
        self.assertEqual(channels.read_slide_channelnames(path), self.common)
        self.assertEqual(channels.write_slide_channelnames(p)[2], "unchanged")

    def test_changed_file_is_kept(self):
        p = self.q("S_TMA2_Scan1.er", self.moved)
        path = channels.slide_channelnames_path(p)
        with open(path, "w") as f:
            f.write("old\n")
        _, _, status = channels.write_slide_channelnames(p)
        self.assertEqual(status, "replaced")
        backups = [f for f in os.listdir(self.d) if ".before_" in f]
        self.assertEqual(len(backups), 1)
        with open(os.path.join(self.d, backups[0])) as f:
            self.assertEqual(f.read(), "old\n")

    def test_all_slides_summary(self):
        for t in (3, 4, 5):
            self.q(f"S_TMA{t}_Scan1.er", self.common)
        for t in (1, 2):
            self.q(f"S_TMA{t}_Scan1.er", self.moved)
        df = channels.write_all_slide_channelnames(self.d, reference=self.common).set_index("slide")
        self.assertEqual(len(df), 5)
        self.assertEqual(df.loc["S_TMA3_Scan1.er", "order"], "A")              # majority order = A
        self.assertEqual(df.loc["S_TMA1_Scan1.er", "order"], "B")
        self.assertTrue(df["same_markers"].all())
        self.assertEqual(df["same_as_reference"].sum(), 3)
        self.assertEqual(df.loc["S_TMA2_Scan1.er", "first_diff_page"], 1)
        for slide in df.index:
            self.assertTrue(os.path.isfile(os.path.join(self.d, slide + channels.SUFFIX)))
        self.assertFalse(os.path.exists(os.path.join(self.d, "channelnames.txt")))   # the single file is not touched

    def test_out_dir(self):
        p = self.q("S_TMA3_Scan1.er", self.common)
        out = os.path.join(self.d, "out")
        os.makedirs(out)
        path, _, _ = channels.write_slide_channelnames(p, out)
        self.assertEqual(os.path.dirname(path), out)


if __name__ == "__main__":
    unittest.main()


class PerRegionTest(unittest.TestCase):
    """Two slides with the same markers in another page order (as TopGut TMA2 vs TMA5)."""

    A = ["DAPI", "CD161", "TFF2", "CD8", "Caveolin"]           # most slides
    B = ["DAPI", "Caveolin", "CD161", "TFF2", "CD8"]           # Caveolin cycle imaged earlier

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        for slide, order in (("S_TMA2_Scan1.er", self.B), ("S_TMA5_Scan1.er", self.A), ("S_TMA6_Scan1.er", self.A)):
            with open(os.path.join(self.d, slide + channels.SUFFIX), "w") as f:
                f.write("\n".join(order) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    @staticmethod
    def region_stack(order, rng):
        """A region TIFF: page k = marker order[k]; each marker has its own level per cell (label 1, 2)."""
        level = {"DAPI": 10, "CD161": 20, "TFF2": 30, "CD8": 40, "Caveolin": 50}
        mask = np.zeros((6, 6), int)
        mask[:3] = 1
        mask[3:] = 2
        stack = np.stack([np.where(mask == 1, level[m], 2 * level[m]) + rng.integers(0, 1, mask.shape) for m in order])
        return stack, mask

    @staticmethod
    def features(stack, mask, names):
        """SPACEc-like feature table: per-label mean of page k, column named names[k] (the channel file)."""
        import pandas as pd
        rows = []
        for lab in (1, 2):
            rows.append({names[k]: float(stack[k][mask == lab].mean()) for k in range(len(names))} | {"label": lab})
        return pd.DataFrame(rows)

    def test_region_lookup(self):
        self.assertEqual(channels.region_slide("S_TMA2_Scan1.er_reg014.tif"), "S_TMA2_Scan1.er")
        self.assertEqual(channels.region_slide("S_TMA2_Scan1.er_reg014_features.csv"), "S_TMA2_Scan1.er")
        self.assertEqual(channels.region_slide("/x/S_TMA2_Scan1.er_reg014.ome.tif"), "S_TMA2_Scan1.er")
        self.assertEqual(channels.region_channels(self.d, "S_TMA2_Scan1.er_reg014"), self.B)
        self.assertEqual(channels.region_channels(self.d, "S_TMA5_Scan1.er_reg001.tif"), self.A)
        with self.assertRaises(channels.ChannelNameError):
            channels.region_channels(self.d, "S_TMA9_Scan1.er_reg001")            # no channel file: stops
        self.assertEqual(channels.pages_of(self.B, ["Caveolin", "CD8"]), [1, 4])
        self.assertEqual(channels.pages_of(self.A, ["Caveolin", "CD8"]), [4, 3])

    def test_feature_columns_by_name_are_equal(self):
        rng = np.random.default_rng(0)
        sB, mask = self.region_stack(self.B, rng)
        sA, _ = self.region_stack(self.A, rng)
        fB = self.features(sB, mask, channels.region_channels(self.d, "S_TMA2_Scan1.er_reg001"))
        fA = self.features(sA, mask, channels.region_channels(self.d, "S_TMA5_Scan1.er_reg001"))
        channels.check_feature_table(fB.columns, self.B)
        channels.check_feature_table(fA.columns, self.A)
        names, order, table = channels.project_channels(self.d, ["S_TMA2_Scan1.er", "S_TMA5_Scan1.er", "S_TMA6_Scan1.er"])
        self.assertEqual(order, self.A)                                           # the order of most slides
        self.assertEqual(table.set_index("slide").loc["S_TMA2_Scan1.er", "order"], "B")
        aB, aA = channels.align_channel_columns(fB, order), channels.align_channel_columns(fA, order)
        self.assertEqual(list(aB.columns), list(aA.columns))
        import pandas as pd
        pd.testing.assert_frame_equal(aB, aA)                                     # same cells, same values per name
        self.assertEqual(aB.loc[0, "Caveolin"], 50.0)
        # the old way: one name list for both slides -> Caveolin of TMA2 would be read from CD8's page
        wrong = self.features(sB, mask, self.A)
        self.assertNotEqual(wrong.loc[0, "Caveolin"], 50.0)
        with self.assertRaises(channels.ChannelNameError):
            channels.check_feature_table(wrong.columns, self.B)                   # made with another slide's file

    def test_missing_marker_stops(self):
        with open(os.path.join(self.d, "S_TMA7_Scan1.er" + channels.SUFFIX), "w") as f:
            f.write("\n".join(["DAPI", "CD161", "TFF2", "CD8"]) + "\n")           # Caveolin missing
        with self.assertRaises(channels.ChannelNameError) as e:
            channels.project_channels(self.d, ["S_TMA5_Scan1.er", "S_TMA6_Scan1.er", "S_TMA7_Scan1.er"])
        self.assertIn("S_TMA7_Scan1.er", str(e.exception))
        self.assertIn("Caveolin", str(e.exception))
        import pandas as pd
        with self.assertRaises(channels.ChannelNameError):
            channels.align_channel_columns(pd.DataFrame(columns=["DAPI", "CD8", "label"]), self.A)

    def test_single_slide_is_unchanged(self):
        import pandas as pd
        df = pd.DataFrame([[1, 2, 3, 4, 5, 9]], columns=self.A + ["label"])
        names, order, _ = channels.project_channels(self.d, ["S_TMA5_Scan1.er"])
        self.assertEqual(order, self.A)
        self.assertIs(channels.align_channel_columns(df, order), df)              # nothing to reorder
