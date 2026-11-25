#!/usr/bin/env python3
"""Decode qptiff pages tile by tile and list the tiles that fail. Reads only.

Notebook 01 reads a page as a whole, so one corrupt tile breaks the whole page (e.g. TMA5 page 91:
one LZW tile, ImcdError IMCD_LZW_TABLE_TOO_SMALL). This tool finds the tile.

Usage
-----
    python tools/check_qptiff_tiles.py <qptiff> [--pages 4 91] [--level 0] [--out tiles.csv]

Pages are 0-based (page 0 = DAPI). Without --pages, every page is checked (about 40 s per page
on WSL at full resolution). Prints and optionally writes: page, tile, row, col, y0, x0 (full-resolution
pixels), file offset, byte count, md5 of the tile bytes (compare with another copy of the file), error.
"""
import argparse
import csv
import hashlib
import sys
import time


def check_page(tf, page, level=0):
    p = tf.series[0].levels[level].pages[page]
    ntx = -(-p.shape[1] // p.tilewidth)
    bad = []
    for i, (off, n) in enumerate(zip(p.dataoffsets, p.databytecounts)):
        data = b""
        try:
            tf.filehandle.seek(off)
            data = tf.filehandle.read(n)
            if len(data) != n:
                raise IOError(f"short read: {len(data)} of {n} bytes")
            if p.decode(data, i)[0] is None:
                raise ValueError("decode returned nothing")
        except Exception as e:
            r, c = divmod(i, ntx)
            bad.append(dict(page=page, tile=i, row=r, col=c, y0=r * p.tilelength, x0=c * p.tilewidth,
                            offset=int(off), bytes=int(n), md5=hashlib.md5(data).hexdigest(),
                            error=f"{type(e).__name__}: {e}"))
    return len(p.dataoffsets), bad


def main():
    import tifffile

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("qptiff")
    ap.add_argument("--pages", type=int, nargs="*")
    ap.add_argument("--level", type=int, default=0)
    ap.add_argument("--out")
    a = ap.parse_args()
    with tifffile.TiffFile(a.qptiff) as tf:
        n_pages = tf.series[0].shape[0]
        pages = a.pages if a.pages else range(n_pages)
        print(f"{a.qptiff}: {n_pages} pages, shape {tf.series[0].levels[a.level].shape}", flush=True)
        all_bad = []
        for pg in pages:
            t0 = time.time()
            n, bad = check_page(tf, pg, a.level)
            all_bad += bad
            print(f"page {pg}: {n} tiles, {len(bad)} failed ({time.time() - t0:.0f} s)", flush=True)
            for b in bad[:10]:
                print(f"  tile {b['tile']} row {b['row']} col {b['col']} (y {b['y0']}, x {b['x0']}) md5 {b['md5']}: {b['error']}")
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["page", "tile", "row", "col", "y0", "x0", "offset", "bytes", "md5", "error"])
            w.writeheader()
            w.writerows(all_bad)
    return 1 if all_bad else 0


if __name__ == "__main__":
    sys.exit(main())
