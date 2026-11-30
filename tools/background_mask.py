#!/usr/bin/env python3
"""Background (glass / air) mask per region, as a QuPath annotation layer (``background: auto``).

Background = every channel at the level of the glass (see phenalizer/background.py), kept away from the cells.
In QuPath the layer can be corrected like any annotation; with ``cut_graph: yes`` in qupath_classes.csv the
hop graph does not cross it (tools/compute_hops.py --classes).

Input (only read):
    --crops DIR        region TIFFs <unique_region>.tif (page k = channel k)
    --cell-masks DIR   cell label masks <unique_region>*.npy / .npz / .tif (> 0 = cell), same size as the crop
    --pixel-um         pixel size of the crops (or --ome-dir: taken from the <unique_region>.json sidecars)
    --annotations DIR  optional preview, the annotations_geojson export: the layer as the analysis uses it (minus every
                       drawn area; pieces inside the tissue touching a tear line dropped). Not for import into QuPath:
                       the hierarchy is applied in tools/compute_hops.py against the current annotations, so the
                       imported layer stays the plain mask (and keeps your hand corrections when tears change).
Output (--out DIR):
    <unique_region>.background.geojson   one annotation, class background: auto (tools/qupath/import_objects.groovy)
    <unique_region>.background.json      parameters, threshold, background fraction
    <unique_region>.background.png       QC: DAPI with the mask (unless --no-qc)

Example:
    python tools/background_mask.py --crops crops --cell-masks seg --ome-dir ome --out background
    "QuPath-0.7.0 (console).exe" script tools/qupath/import_objects.groovy -a <project.qpproj> -a <background dir>
"""
import argparse
import glob
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phenalizer import background as bg  # noqa: E402


def load_cell_mask(folder, region):
    import numpy as np
    for pat in (f"{region}_cells.npy", f"{region}*.npy", f"{region}*.npz", f"{region}*.tif", f"{region}*.tiff"):
        hits = sorted(glob.glob(os.path.join(folder, pat)))
        if hits:
            p = hits[0]
            if p.endswith(".npy"):
                return np.load(p, mmap_mode="r") > 0, p
            if p.endswith(".npz"):
                z = np.load(p)
                return z[z.files[0]] > 0, p
            import tifffile
            return tifffile.imread(p) > 0, p
    return None, None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crops", required=True)
    ap.add_argument("--cell-masks", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--regions", nargs="*", help="unique_region names (default: every crop)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pixel-um", type=float)
    g.add_argument("--ome-dir", help="folder with the <unique_region>.json sidecars (pixel size)")
    ap.add_argument("--ds", type=int, default=2, help="downsampling factor for the mask (default 2)")
    d = bg.DEFAULTS
    ap.add_argument("--score", choices=["max", "3rd"], default=d["score"])
    ap.add_argument("--k", type=float, default=d["k"], help=f"threshold = glass median + k MAD of the score (default {d['k']:g})")
    ap.add_argument("--cell-um", type=float, default=d["cell_um"], help=f"min distance to a cell pixel (default {d['cell_um']})")
    ap.add_argument("--open-um", type=float, default=d["open_um"], help=f"opening radius (default {d['open_um']})")
    ap.add_argument("--min-area-um2", type=float, default=d["min_area_um2"])
    ap.add_argument("--far-um", type=float, default=d["far_um"], help="glass reference: farther than this from any cell")
    ap.add_argument("--simplify-px", type=float, default=1.0, help="polygon simplification, full-res px (default 1)")
    ap.add_argument("--annotations", help="annotations_geojson folder (hierarchy: drawn areas and tears win)")
    ap.add_argument("--classes", help="projects/<name>/qupath_classes.csv for --annotations")
    ap.add_argument("--label", default="auto", help="class label in the background layer (default auto)")
    ap.add_argument("--no-qc", action="store_true")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)

    import numpy as np
    import tifffile

    crops = sorted(glob.glob(os.path.join(a.crops, "*.tif")))
    regions = a.regions or [_region_of(p) for p in crops]
    polygons = None
    if a.annotations:
        from phenalizer import annotations as ann
        from phenalizer import hops
        scheme = ann.read_class_scheme(a.classes) if a.classes else None
        polygons, _, _, _ = ann.read_annotations(a.annotations, scheme=scheme)
    os.makedirs(a.out, exist_ok=True)
    for region in regions:
        out = os.path.join(a.out, region + ".background")
        if os.path.exists(out + ".geojson") and not a.overwrite:
            print(f"{region}: exists, skipped (--overwrite)"); continue
        t0 = time.time()
        crop = next((p for p in (os.path.join(a.crops, region + ".tif"), os.path.join(a.crops, region + ".ome.tif"))
                     if os.path.isfile(p)), None)
        if crop is None:
            print(f"ERROR {region}: no {region}.tif / .ome.tif in {a.crops}"); continue
        cells, cpath = load_cell_mask(a.cell_masks, region)
        if cells is None:
            print(f"ERROR {region}: no cell mask in {a.cell_masks}"); continue
        if a.ome_dir:
            with open(os.path.join(a.ome_dir, region + ".json")) as f:
                px = float(json.load(f)["pixel_size_um"][0])
        else:
            px = a.pixel_um
        with tifffile.TiffFile(crop) as t:
            shp = t.pages[0].shape
            if tuple(cells.shape) != tuple(shp):
                print(f"ERROR {region}: cell mask {cells.shape} != crop {shp}"); continue
            stack = np.stack([bg.downsample_mean(p.asarray(), a.ds) for p in t.pages])
        cm = bg.downsample_any(np.asarray(cells), a.ds)
        try:
            m, info = bg.background_mask(stack, cm, px * a.ds, score=a.score, k=a.k, cell_um=a.cell_um,
                                         open_um=a.open_um, min_area_um2=a.min_area_um2, far_um=a.far_um)
        except ValueError as e:
            print(f"ERROR {region}: {e}"); continue
        if polygons is not None:
            rp = polygons[polygons["unique_region"] == region]
            sub = rp["layer"].isin(hops.SUBORDINATE_LAYERS)
            areas = [g for g in rp.loc[~sub, "geometry"] if g.geom_type in ("Polygon", "MultiPolygon")]
            tears = list(rp.loc[(rp["layer"] == "integrity") & (rp["label"] == "tear"), "geometry"])
            m, hinfo = bg.apply_hierarchy(m, a.ds, areas, tears)
            info.update(hinfo, n_areas=len(areas), n_tears=len(tears), annotations=os.path.abspath(a.annotations))
            info["background_fraction"] = float(m.mean())
        geom = bg.mask_to_polygons(m, ds=a.ds, simplify_px=a.simplify_px)
        bg.write_geojson(out + ".geojson", geom, label=a.label, properties={"unique_region": region})
        info.update(unique_region=region, crop=os.path.abspath(crop), cell_mask=os.path.abspath(cpath), ds=a.ds,
                    simplify_px=a.simplify_px, n_polygons=len(getattr(geom, "geoms", [geom])),
                    area_um2=float(geom.area * px * px), created=time.strftime("%Y-%m-%dT%H:%M:%S"))
        with open(out + ".json", "w") as f:
            json.dump(info, f, indent=1)
        if not a.no_qc:
            qc_figure(out + ".png", stack[0], m, cm, region, info)
        print(f"{region}: background {100 * info['background_fraction']:.1f}% of the image, "
              f"{info['n_polygons']} pieces, threshold z {info['threshold']:.3g}, glass called background "
              f"{100 * info['glass_called_background']:.1f}% ({time.time() - t0:.0f} s)", flush=True)


def _region_of(path):
    b = os.path.basename(path)
    return b[:-len(".ome.tif")] if b.endswith(".ome.tif") else b[:-len(".tif")]


def qc_figure(path, dapi, m, cm, region, info):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    d = np.clip(dapi / (np.percentile(dapi, 99.5) + 1e-6), 0, 1)
    rgb = np.dstack([d] * 3) * 0.85
    rgb[m] = rgb[m] * 0.3 + np.array([0.0, 0.604, 0.663]) * 0.7          # BIH Mineral
    rgb[cm & ~m] = rgb[cm & ~m] * 0.6 + np.array([0.616, 0.447, 0.125]) * 0.4   # cells: BIH Gold
    fig, ax = plt.subplots(figsize=(10, 10 * m.shape[0] / m.shape[1]))
    ax.imshow(rgb, interpolation="nearest"); ax.set_axis_off()
    ax.set_title(f"{region}\nbackground (teal) {100 * info['background_fraction']:.1f}%, cells gold; "
                 f"{info['score']} z < glass median + {info['k']:g} MAD, > {info['cell_um']:g} µm from cells", fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
