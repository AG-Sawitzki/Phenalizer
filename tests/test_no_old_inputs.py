"""No code reads settings.draft.yaml or the single channelnames.txt any more (2026-12-08).

Every slide has its own <slide>_channelnames.txt (TopGut TMA1/TMA2 have pages 62-95 in another order), and
the TopGut settings live in settings.yaml. Scanned: tools/, phenalizer/, notebooks/, projects/test_run/ and
projects/TopGut_PCF_analysis/ (KFO_project7 and docs/updates are not scanned). Notebooks: code cells only.

A read of the single file = the bare name as a string or path: 'channelnames.txt', "channelnames.txt",
.../channelnames.txt. Per-slide names (<slide>_channelnames.txt, f"{stem}_channelnames.txt") and prose do not
count. projects/TopGut_PCF_analysis is checked where it has settings.yaml (branch project/TopGut_mainrun); on
main it still holds the old notebooks, which sync_notebooks.py does not replace there.
"""
import json
import os
import re
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SINGLE = re.compile(r"""['"]channelnames\.txt['"]|/channelnames\.txt\b""")
DRAFT = "settings.draft.yaml"
TEXT = (".py", ".sh", ".sbatch", ".conf", ".yaml", ".yml", ".groovy", ".txt", ".csv", ".json")

# Known uses of the single file, on purpose (not part of the pipeline). Each needs a reason.
ALLOWED = {
    ("tools/check_channel_order.py", "channelnames.txt"): "diagnostic: compares each qptiff with the single file",
    ("tools/write_slide_channelnames.py", "channelnames.txt"): "compares the new per-slide files with the single "
                                                               "file, only if it is there",
    ("phenalizer/utils.py", "channelnames.txt"): "writes the single file (optional cell of notebook 00), no read",
}


def scan_roots():
    roots = ["tools", "phenalizer", "notebooks", "projects/test_run"]
    if os.path.exists(os.path.join(REPO, "projects", "TopGut_PCF_analysis", "settings.yaml")):
        roots.append("projects/TopGut_PCF_analysis")
    return roots


def lines_of(path):
    """(location, line) of the code in a file: notebook code cells, or every line of a text file."""
    if path.endswith(".ipynb"):
        with open(path, encoding="utf-8") as f:
            nb = json.load(f)
        for i, c in enumerate(nb.get("cells", [])):
            if c.get("cell_type") == "code":
                for ln in "".join(c.get("source", [])).splitlines():
                    yield f"cell {i}", ln
    elif path.endswith(TEXT):
        with open(path, encoding="utf-8", errors="replace") as f:
            for n, ln in enumerate(f, 1):
                yield f"line {n}", ln


def findings():
    out = []
    for root in scan_roots():
        for d, dirs, files in os.walk(os.path.join(REPO, root)):
            dirs[:] = [x for x in dirs if x not in ("__pycache__", ".ipynb_checkpoints")]
            for name in files:
                path = os.path.join(d, name)
                rel = os.path.relpath(path, REPO)
                if name == DRAFT:
                    out.append(f"{rel}: the file {DRAFT} itself")
                for where, ln in lines_of(path):
                    if DRAFT in ln:
                        out.append(f"{rel} {where}: {DRAFT}: {ln.strip()[:120]}")
                    if SINGLE.search(ln) and (rel, "channelnames.txt") not in ALLOWED:
                        out.append(f"{rel} {where}: single channelnames.txt: {ln.strip()[:120]}")
    return out


class NoOldInputs(unittest.TestCase):
    def test_no_draft_settings_and_no_single_channelnames(self):
        found = findings()
        self.assertEqual(found, [], "old inputs still read:\n" + "\n".join(found))

    def test_pattern(self):
        hits = ["open(os.path.join(data_path, 'channelnames.txt'))", 'ln -s "$Q/channelnames.txt" x',
                'Path(d) / "channelnames.txt"']
        misses = ['f"{stem}_channelnames.txt"', "os.path.join(q, name + '_channelnames.txt')",
                  "# the single channelnames.txt is not read", 'f"channelnames.txt ({n}) and qptiff differ"',
                  "`<slide>_channelnames.txt`"]
        for s in hits:
            self.assertTrue(SINGLE.search(s), s)
        for s in misses:
            self.assertFalse(SINGLE.search(s), s)

    def test_allowed_files_exist(self):
        # an exception for a file that is gone or no longer uses the name is stale: remove it from ALLOWED
        for rel, _ in ALLOWED:
            with open(os.path.join(REPO, rel), encoding="utf-8") as f:
                self.assertRegex(f.read(), SINGLE, rel)


if __name__ == "__main__":
    unittest.main()
