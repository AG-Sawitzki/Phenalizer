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
