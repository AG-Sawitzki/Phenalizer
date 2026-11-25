#!/usr/bin/env python3
"""Scan region TIFFs for eosinophil candidates (dark-zone detector, phenalizer/eosinophil.py). Reads only.

Usage
-----
    python tools/eosinophil_scan.py <folder or .tif files> --out <dir> [--masks <dir>] [--offsets <csv>]

    inputs          region TIFFs, or folders searched for *.tif (recursively)
    --out           output folder (created)
    --masks         folder with <region>_masks.npz (phenalizer.pdo.export_masks); adds the Mesmer label
                    under each candidate and the label with the largest overlap within 10 px
    --offsets       region_offsets.csv from tools/check_region_map.py; adds <region>_candidates.geojson
                    in qptiff coordinates (QuPath: File > Import objects), one point per candidate at
                    cell_x / cell_y (the bright cell beside the rims), and qptiff_x / qptiff_y columns
    --skip-existing skip regions that already have <region>_candidates.csv
    --no-pictures   no overview / gallery PNGs

Per region: <region>_candidates.csv, <region>_controls.csv, <region>_overview.png, <region>_gallery.png;
one line per region in summary.csv. <region> = file name of the TIFF without .tif.

Marker readout: mean in a disk of 6 px around each candidate / control for the pages in
phenalizer.eosinophil.MARKER_PAGES. "_pct" = percentile among disk means at 20000 random inner-zone
pixels; the summary shares are the share of inner candidates and of controls above that P95.

Uses the phenalizer/ next to this file (a worktree), not an installed package.
"""
import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from phenalizer import eosinophil as eo  # noqa: E402

MAGENTA, ORANGE, TEXT = (255, 0, 255), (255, 170, 0), (0, 55, 84)
GEO_CLASS = {"inner": ("Eosinophil candidate", [255, 0, 255]),
             "nogo": ("Eosinophil candidate (no-go)", [255, 170, 0])}


def fonts():
    from PIL import ImageFont
    try:
        f = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
        return ImageFont.truetype(f, 20), ImageFont.truetype(f, 13)
    except OSError:
        return ImageFont.load_default(size=20), ImageFont.load_default(size=13)


def norm8(a, lo=1, hi=99.7):
    a = a.astype(np.float32)
    lo_v, hi_v = np.percentile(a, [lo, hi])
    return (255 * np.clip((a - lo_v) / (hi_v - lo_v + 1e-9), 0, 1)).astype(np.uint8)


def overview_png(path, region, total, tissue, edge, cand, nogo_px, ds=4):
    from PIL import Image, ImageDraw
    F, Fs = fonts()
    H, W = total.shape
    h, w = H // ds, W // ds
    g = norm8(np.log1p(total[: h * ds, : w * ds].reshape(h, ds, w, ds).mean((1, 3))))
    tis, ed = tissue[::ds, ::ds][:h, :w], edge[::ds, ::ds][:h, :w]
    rgb = np.stack([g, g, g], -1).astype(np.float32)
    nogo = tis & (ed < nogo_px)
    rgb[nogo] = rgb[nogo] * 0.6 + np.array([234, 84, 81]) * 0.4
    rgb[~tis] *= 0.5
    im = Image.fromarray(rgb.astype(np.uint8))
    d = ImageDraw.Draw(im)
    for q in cand.itertuples():
        x, y, r = q.x / ds, q.y / ds, 9
        d.ellipse([x - r, y - r, x + r, y + r], outline=MAGENTA if q.zone == "inner" else ORANGE, width=2)
    n_in = int((cand["zone"] == "inner").sum())
    cv = Image.new("RGB", (max(im.width, 900), im.height + 60), "white")
    cv.paste(im, (0, 60))
    dd = ImageDraw.Draw(cv)
    dd.text((8, 6), f"{short_name(region)}: {len(cand)} candidates, {n_in} inner (magenta), {len(cand) - n_in} no-go (orange)",
            fill=TEXT, font=F)
    dd.text((8, 34), f"reddish band = no-go zone ({nogo_px} px from tissue edge); dimmed = outside tissue mask; "
            f"{ds}x binned", fill=TEXT, font=Fs)
    cv.save(path)


def gallery_png(path, region, total, zero_count, cand, n=48, r=32, seed=0):
    from PIL import Image, ImageDraw
    _, Fs = fonts()
    if cand.empty:
        return
    order = np.random.default_rng(seed).permutation(len(cand))[:n]
    tiles = []
    for i in order:
        q = cand.iloc[i]
        x, y = int(round(q.x)), int(round(q.y))
        a = np.zeros((2 * r, 2 * r), np.float32)
        z = np.zeros((2 * r, 2 * r), np.float32)
        H, W = total.shape
        y0, x0 = y - r, x - r
        ys, xs = slice(max(0, y0), min(H, y0 + 2 * r)), slice(max(0, x0), min(W, x0 + 2 * r))
        ty, tx = slice(ys.start - y0, ys.stop - y0), slice(xs.start - x0, xs.stop - x0)
        a[ty, tx] = np.log1p(total[ys, xs].astype(np.float32))
        z[ty, tx] = zero_count[ys, xs]
        A1 = Image.fromarray(norm8(a, 1, 99.5)).convert("RGB")
        zz = (np.clip(z / eo.N_MARKER_PAGES, 0, 1) * 255).astype(np.uint8)
        A2 = Image.fromarray(np.stack([zz, zz * 0, zz], -1))
        T = Image.new("RGB", (8 * r + 4, 4 * r + 18), "white")
        T.paste(A1.resize((4 * r, 4 * r), Image.NEAREST), (0, 18))
        T.paste(A2.resize((4 * r, 4 * r), Image.NEAREST), (4 * r + 4, 18))
        ImageDraw.Draw(T).text((2, 2), f"#{int(q.candidate)} {q.zone} ({x},{y})", fill=TEXT, font=Fs)
        tiles.append(T)
    cols = 4
    rows = (len(tiles) + cols - 1) // cols
    G = Image.new("RGB", (cols * (tiles[0].width + 10), rows * (tiles[0].height + 10) + 30), "white")
    ImageDraw.Draw(G).text((6, 6), f"{short_name(region)}: candidates (left: sum of {eo.N_MARKER_PAGES} channels, log; right: "
                           "zero count, magenta = many channels exactly 0). 64x64 px each, 2x zoom.", fill=TEXT, font=Fs)
    for k, T in enumerate(tiles):
        G.paste(T, ((k % cols) * (T.width + 10), 30 + (k // cols) * (T.height + 10)))
    G.save(path)


def write_geojson(path, cand, dx, dy):
    import json
    feats = []
    for q in cand.itertuples():
        name, color = GEO_CLASS[q.zone]
        # the cell beside the rims; +0.5 because QuPath puts pixel i's centre at i + 0.5
        px, py = (q.cell_x, q.cell_y) if q.cell_x == q.cell_x else (q.x, q.y)
        feats.append({"type": "Feature",
                      "geometry": {"type": "Point", "coordinates": [float(px + dx + 0.5), float(py + dy + 0.5)]},
                      "properties": {"objectType": "annotation", "name": f"eos {int(q.candidate)}",
                                     "classification": {"name": name, "color": color}}})
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": feats}, f)


def short_name(region):
    """'..._TMA2_Scan1.er_reg021' -> 'TMA2 reg021' (titles only)."""
    import re
    t, r = re.search(r"TMA\d+", region), re.search(r"reg\d+", region)
    return f"{t.group(0) if t else ''} {r.group(0)}".strip() if r else region


def find_masks(masks_dir, region):
    p = Path(masks_dir) / f"{region}_masks.npz"
    return p if p.exists() else None


def scan(tif, out, a, offsets):
    t0 = time.time()
    region = tif.stem
    pages = eo.MARKER_PAGES
    data = eo.read_region(str(tif), keep_pages=pages.values())
    t_read = time.time() - t0
    total, zc = data["total"], data["zero_count"]
    res = eo.detect(total, zc, data["dapi"], low=a.low, high=a.high, nogo_px=a.nogo_px, link_px=a.link_px,
                    bright_cut=a.bright_cut)
    tissue, edge, obj, cand = res["tissue"], res["edge"], res["objects"], res["candidates"]
    inner = eo.inner_zone(tissue, edge, a.nogo_px)
    cx, cy = cand["x"].to_numpy(float), cand["y"].to_numpy(float)
    kx, ky = eo.bright_controls(total, inner, cx, cy, bright_cut=a.bright_cut, max_n=a.n_controls)
    ctrl = pd.DataFrame({"x": kx, "y": ky, "total": total[ky.astype(int), kx.astype(int)] if len(kx) else []})
    row = {}
    for name, page in pages.items():
        img = data["pages"][page]
        ref = np.sort(eo.tissue_reference(img, inner))
        p95 = float(np.percentile(ref, 95)) if len(ref) else np.nan
        for df, xs, ys in ((cand, cx, cy), (ctrl, kx, ky)):
            v = eo.disk_means(img, xs, ys)
            df[name] = np.round(v, 1)
            df[name + "_pct"] = np.round(np.searchsorted(ref, v) / max(len(ref), 1) * 100, 1)
        ci = cand[cand["zone"] == "inner"]
        row[f"{name}_p95"] = round(p95, 1)
        row[f"{name}_cand_share"] = round(float((ci[name] > p95).mean()), 2) if len(ci) else np.nan
        row[f"{name}_ctrl_share"] = round(float((ctrl[name] > p95).mean()), 2) if len(ctrl) else np.nan
    n_cells = np.nan
    if a.masks:
        mp = find_masks(a.masks, region)
        if mp is None:
            print(f"  no masks for {region} in {a.masks}")
        else:
            masks = np.load(mp)["masks"]
            if masks.shape != total.shape:
                print(f"  masks {masks.shape} != image {total.shape}; skipped")
            else:
                cand["mesmer_label"], cand["mesmer_label_near10"] = eo.mask_labels(masks, cx, cy)
                n_cells = int(len(np.unique(masks)) - (masks.min() == 0))
    if offsets is not None:
        if region in offsets.index:
            dx, dy = offsets.loc[region, ["x", "y"]]
            cand["qptiff_x"], cand["qptiff_y"] = cand["cell_x"] + dx + 0.5, cand["cell_y"] + dy + 0.5
            write_geojson(out / f"{region}_candidates.geojson", cand, dx, dy)
        else:
            print(f"  {region} not in --offsets; no geojson")
    cand.to_csv(out / f"{region}_candidates.csv", index=False)
    ctrl.to_csv(out / f"{region}_controls.csv", index=False)
    if not a.no_pictures:
        overview_png(out / f"{region}_overview.png", region, total, tissue, edge, cand, a.nogo_px)
        gallery_png(out / f"{region}_gallery.png", region, total, zc, cand)
    tis_tot = total[tissue]
    cls = obj["cls"].value_counts()
    n_inner = int((cand["zone"] == "inner").sum())
    summary = dict(region=region, height=total.shape[0], width=total.shape[1], tissue_px=int(tissue.sum()),
                   cand_inner=n_inner, cand_nogo=len(cand) - n_inner, rims=int(cls.get("rim", 0)),
                   specks=int(cls.get("speck", 0)), dim_tissue=int(cls.get("dim_tissue", 0)),
                   dark_other=int(cls.get("dark_other", 0)),
                   total_p99=float(np.percentile(tis_tot, 99)) if len(tis_tot) else np.nan,
                   total_p999=round(float(np.percentile(tis_tot, 99.9))) if len(tis_tot) else np.nan,
                   n_controls=len(ctrl), n_cells=n_cells,
                   cand_per_cell=round(len(cand) / n_cells, 5) if n_cells == n_cells and n_cells else np.nan,
                   **row, read_s=round(t_read, 1), run_s=round(time.time() - t0, 1))
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--masks")
    ap.add_argument("--offsets")
    ap.add_argument("--skip-existing", action="store_true")
    ap.add_argument("--no-pictures", action="store_true")
    ap.add_argument("--low", type=int, default=35)
    ap.add_argument("--high", type=int, default=55)
    ap.add_argument("--bright-cut", type=float, default=60000)
    ap.add_argument("--nogo-px", type=int, default=150)
    ap.add_argument("--link-px", type=float, default=20)
    ap.add_argument("--n-controls", type=int, default=200)
    a = ap.parse_args()

    tifs = []
    for p in map(Path, a.inputs):
        tifs += sorted(p.rglob("*.tif")) if p.is_dir() else [p]
    if not tifs:
        sys.exit("no .tif found")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    offsets = pd.read_csv(a.offsets).set_index("region") if a.offsets else None
    summary_path = out / "summary.csv"
    for i, tif in enumerate(tifs, 1):
        if a.skip_existing and (out / f"{tif.stem}_candidates.csv").exists():
            print(f"[{i}/{len(tifs)}] {tif.stem}: exists, skipped")
            continue
        print(f"[{i}/{len(tifs)}] {tif.stem}", flush=True)
        try:
            s = scan(tif, out, a, offsets)
        except Exception as e:   # one broken region must not stop a TMA
            print(f"  FAILED: {type(e).__name__}: {e}", flush=True)
            s = dict(region=tif.stem, error=f"{type(e).__name__}: {e}")
        old = pd.read_csv(summary_path) if summary_path.exists() else pd.DataFrame()
        if len(old):
            old = old[old["region"] != s["region"]]
        pd.concat([old, pd.DataFrame([s])], ignore_index=True).sort_values("region").to_csv(summary_path, index=False)
        if "error" not in s or pd.isna(s.get("error")):
            print(f"  candidates {s['cand_inner']} inner + {s['cand_nogo']} no-go, specks {s['specks']}, "
                  f"Gal-10 {s['Galectin-10_cand_share']}/{s['Galectin-10_ctrl_share']}, "
                  f"MPO {s['MPO_cand_share']}/{s['MPO_ctrl_share']}, read {s['read_s']} s, total {s['run_s']} s",
                  flush=True)


if __name__ == "__main__":
    main()
