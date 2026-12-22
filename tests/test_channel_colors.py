import os
import tempfile
import unittest

from phenalizer import ome


class EnsureChannelColors(unittest.TestCase):
    def test_new_table_then_top_up(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "projects", "P", "channel_colors.csv")
            created, added = ome.ensure_channel_colors(path, ["DAPI", "CD45", "F4/80", "MHC II", "CD45"])
            self.assertTrue(created)
            self.assertEqual(added, ["DAPI", "CD45", "F4/80", "MHC II"])
            t = ome.read_channel_colors(path)
            self.assertEqual(t["DAPI"], "0000FF")
            self.assertEqual(len(set(t.values())), 4)
            self.assertNotIn("0000FF", [t[m] for m in ("CD45", "F4/80", "MHC II")])
            # a hand edit stays, a known marker is not touched, a new one is appended with an unused colour
            with open(path) as f:
                text = f.read().replace("CD45,,FF0000", "CD45,leukocytes,C8C8C8")
            with open(path, "w") as f:
                f.write(text)
            created, added = ome.ensure_channel_colors(path, ["DAPI", "CD45", "Ki67"])
            self.assertFalse(created)
            self.assertEqual(added, ["Ki67"])
            t = ome.read_channel_colors(path)
            self.assertEqual(t["CD45"], "C8C8C8")
            self.assertNotIn(t["Ki67"], [t[m] for m in t if m != "Ki67"])
            with open(path) as f:
                self.assertIn("CD45,leukocytes,C8C8C8", f.read())
            self.assertEqual(ome.ensure_channel_colors(path, ["Ki67", "DAPI"]), (False, []))

    def test_many_markers_all_distinct(self):
        import colorsys
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "c.csv")
            names = ["DAPI"] + [f"M{i}" for i in range(150)]
            ome.ensure_channel_colors(path, names)
            t = ome.read_channel_colors(path)
            others = [t[n] for n in names[1:]]
            self.assertEqual(len(set(others)), 150)
            for c in others:
                self.assertNotIn(c, ("0000FF", "FFFFFF", "000000"))
                h, s, v = colorsys.rgb_to_hsv(*(int(c[i:i + 2], 16) / 255 for i in (0, 2, 4)))
                if s > 0.2 and c not in ome.STARTER_PALETTE:
                    self.assertFalse(195 <= h * 360 <= 265, c)
            # top-up after 150: still new colours
            ome.ensure_channel_colors(path, names + ["X1", "X2"])
            t = ome.read_channel_colors(path)
            self.assertEqual(len(set(t.values())), 153)

    def test_comma_in_name(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "c.csv")
            ome.ensure_channel_colors(path, ["DAPI", "HLA-A,B,C"])
            self.assertIn("HLA-A,B,C", ome.read_channel_colors(path))


if __name__ == "__main__":
    unittest.main()
