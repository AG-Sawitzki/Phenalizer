#!/usr/bin/env python3
"""Remove outputs and execution counts from Jupyter notebooks.

Usage
-----
    python3 tools/strip_outputs.py notebook.ipynb [more.ipynb ...]   # rewrites the files
    python3 tools/strip_outputs.py --stdin < in.ipynb > out.ipynb     # used by the git filter

No third-party packages needed.
"""
import json
import sys


def strip(nb):
    for cell in nb.get("cells", []):
        if cell.get("cell_type") == "code":
            cell["outputs"] = []
            cell["execution_count"] = None
    return nb


def dump(nb, handle):
    json.dump(nb, handle, indent=1, ensure_ascii=False)
    handle.write("\n")


def main(argv):
    if argv[1:] == ["--stdin"]:
        data = sys.stdin.buffer.read().decode("utf-8")
        try:
            nb = json.loads(data)
        except ValueError:
            sys.stdout.write(data)  # not a notebook: pass through unchanged
            return 0
        dump(strip(nb), sys.stdout)
        return 0
    if len(argv) < 2:
        print(__doc__)
        return 1
    for path in argv[1:]:
        with open(path, encoding="utf-8") as fh:
            nb = json.load(fh)
        with open(path, "w", encoding="utf-8") as fh:
            dump(strip(nb), fh)
        print("stripped", path)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
