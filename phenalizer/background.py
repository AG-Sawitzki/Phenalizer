"""Background (glass / air) mask of a region image, for QuPath and for cutting the hop graph.

Background = pixels where every channel stays at the level of the glass. The glass reference is taken from
the pixels far from any cell (``far_um``); per channel the image is smoothed, then expressed as a robust z
against that reference (median, 1.4826 MAD). A pixel is background when the largest channel z (``score``
"max": one channel with signal keeps it tissue) is below median + ``k`` MAD of the same score over the glass
reference, it is more than ``cell_um`` from any cell-mask pixel, it survives an opening with a disk of
``open_um`` (removes narrow gaps between cells) and its piece is at least ``min_area_um2``.

Median and MAD, not a quantile: the reference also holds tissue without nuclei (red blood cells, matrix,
debris), which moved a q99 threshold up to tissue level in 4 of 18 ITCAIM punches; median + 6 MAD stayed at
z 6.6-10.8 in all of them (docs/updates/2026-11-28_background_mask.md).

Works on a downsampled stack (``ds``: the factor relative to the full-resolution image); the polygons are
returned in full-resolution pixel coordinates (pixel i spans [i, i+1)), like QuPath and the cell x/y.
Needs numpy, scipy, scikit-image, shapely; no SPACEc.
"""
import json

import numpy as np
from scipy import ndimage as ndi

DEFAULTS = dict(score="max", k=6.0, cell_um=4.0, open_um=2.0, min_area_um2=25.0, far_um=40.0, smooth_um=1.0)


def downsample_mean(img, ds):
    """Mean over ds x ds blocks (the last partial row/column is dropped)."""
    if ds == 1:
        return np.asarray(img, np.float32)
    h, w = (img.shape[0] // ds) * ds, (img.shape[1] // ds) * ds
    return np.asarray(img[:h, :w], np.float32).reshape(h // ds, ds, w // ds, ds).mean((1, 3))


def downsample_any(mask, ds):
    """True where any pixel of the ds x ds block is True."""
    if ds == 1:
        return np.asarray(mask, bool)
    h, w = (mask.shape[0] // ds) * ds, (mask.shape[1] // ds) * ds
    return np.asarray(mask[:h, :w], bool).reshape(h // ds, ds, w // ds, ds).any((1, 3))


def channel_scores(stack, glass, smooth_px=1.0, score="max"):
    """Per-channel robust z against the glass pixels; returns the max (or "3rd": third largest) over channels."""
    best = None
    top = []
    for c in range(stack.shape[0]):
        s = ndi.gaussian_filter(np.asarray(stack[c], np.float32), smooth_px) if smooth_px else np.asarray(stack[c], np.float32)
        g = s[glass]
        med = np.median(g)
        z = (s - med) / (1.4826 * np.median(np.abs(g - med)) + 1e-6)
        if score == "max":
            best = z if best is None else np.maximum(best, z)
        else:
            top.append(z)
    if score == "max":
        return best
    if score == "3rd":
        return np.sort(np.stack(top), axis=0)[-3]
    raise ValueError(f"score must be 'max' or '3rd', not {score!r}")


def background_mask(stack, cell_mask, px_um, score="max", k=6.0, cell_um=4.0, open_um=2.0, min_area_um2=25.0,
                    far_um=40.0, smooth_um=1.0):
    """Background mask of a (channels, y, x) stack; ``cell_mask`` True on cell pixels (same y, x); ``px_um`` the
    pixel size of the stack. Returns (mask, info)."""
    from skimage import morphology
    cell_mask = np.asarray(cell_mask, bool)[:stack.shape[1], :stack.shape[2]]
    dist_um = ndi.distance_transform_edt(~cell_mask) * px_um
    glass = dist_um > far_um
    if glass.sum() < 1000:
        raise ValueError(f"only {int(glass.sum())} pixels farther than {far_um} µm from any cell: no glass reference")
    S = channel_scores(stack, glass, smooth_um / px_um, score)
    g = S[glass]
    med = float(np.median(g))
    mad = float(1.4826 * np.median(np.abs(g - med)))
    thr = med + k * mad
    m = (S < thr) & (dist_um > cell_um)
    r = int(round(open_um / px_um))
    if r:
        m = morphology.binary_opening(m, morphology.disk(r))
    m = morphology.remove_small_objects(m, max(1, int(round(min_area_um2 / px_um ** 2))))
    info = dict(score=score, k=k, threshold=thr, glass_score_median=med, glass_score_mad=mad,
                glass_called_background=float(m[glass].mean()), cell_um=cell_um, open_um=open_um, min_area_um2=min_area_um2,
                far_um=far_um, smooth_um=smooth_um, px_um=px_um, n_glass_px=int(glass.sum()),
                background_fraction=float(m.mean()))
    return m, info


def mask_to_polygons(mask, ds=1, simplify_px=0.0):
    """shapely (Multi)Polygon of a boolean mask, in full-resolution pixel coordinates (mask pixel j covers
    full-res [j*ds, (j+1)*ds)). Holes are kept; each connected piece is one polygon."""
    import shapely
    from shapely.geometry import Polygon
    from skimage import measure
    lab, n = ndi.label(mask)
    polys = []
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        if sl is None:
            continue
        sub = np.pad(lab[sl] == i, 1)
        cs = measure.find_contours(sub.astype(np.uint8), 0.5)
        if not cs:
            continue
        y0, x0 = sl[0].start - 1, sl[1].start - 1
        rings = [np.column_stack([(c[:, 1] + x0 + 0.5) * ds, (c[:, 0] + y0 + 0.5) * ds]) for c in cs if len(c) >= 4]
        rings.sort(key=lambda r: -abs(_area(r)))
        p = Polygon(rings[0], [r for r in rings[1:]]).buffer(0) if rings else None
        if p is not None and not p.is_empty:
            polys.append(p.simplify(simplify_px) if simplify_px else p)
    if not polys:
        return shapely.geometry.MultiPolygon()
    g = shapely.union_all(polys) if len(polys) > 1 else polys[0]
    return g


def _area(r):
    x, y = r[:, 0], r[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def write_geojson(path, geom, layer="background", label="auto", color=(200, 200, 200), properties=None):
    """One QuPath annotation (FeatureCollection with one feature) holding the whole geometry."""
    import shapely.geometry
    feat = {"type": "Feature", "geometry": shapely.geometry.mapping(geom),
            "properties": {"objectType": "annotation",
                           "classification": {"names": [layer, label], "color": list(color)},
                           "layer": layer, "label": label, "class": f"{layer}:{label}", **(properties or {})}}
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": [feat]}, f)


def rasterise(geoms, shape, ds=1):
    """Bool mask (shape) of the pixels whose centre ((j + 0.5) * ds in full-res px) lies in any of ``geoms``."""
    import shapely
    out = np.zeros(shape, bool)
    for g in geoms:
        if g is None or g.is_empty:
            continue
        x0, y0, x1, y1 = g.bounds
        c0, c1 = max(0, int(np.floor(x0 / ds - 0.5))), min(shape[1], int(np.ceil(x1 / ds + 0.5)))
        r0, r1 = max(0, int(np.floor(y0 / ds - 0.5))), min(shape[0], int(np.ceil(y1 / ds + 0.5)))
        if c1 <= c0 or r1 <= r0:
            continue
        yy, xx = np.mgrid[r0:r1, c0:c1]
        shapely.prepare(g)
        out[r0:r1, c0:c1] |= shapely.contains_xy(g, (xx + 0.5) * ds, (yy + 0.5) * ds)
    return out


def apply_hierarchy(mask, ds=1, areas=(), tears=(), tear_width_px=2.0):
    """The background as the lowest layer: minus every other area annotation (``areas``, full-res polygons), and
    without the pieces inside the tissue that touch a tear line (``tears``, full-res lines): a dim tear gap is
    not background. Pieces touching the image border (the glass around the tissue) are kept; the hop graph
    does not let the background cut an edge across a tear anyway (phenalizer.hops.region_graph).

    Returns (mask, info) with the pixels removed per rule."""
    m = np.asarray(mask, bool).copy()
    info = {"removed_by_areas_px": 0, "removed_tear_pieces": 0, "removed_by_tears_px": 0}
    if len(areas):
        a = rasterise(areas, m.shape, ds) & m
        info["removed_by_areas_px"] = int(a.sum())
        m &= ~a
    if len(tears):
        t = rasterise([g.buffer(max(tear_width_px, ds)) for g in tears], m.shape, ds)
        lab, _ = ndi.label(m)
        border = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
        hit = np.setdiff1d(np.unique(lab[t & m]), np.append(border, 0))
        if len(hit):
            r = np.isin(lab, hit)
            info["removed_tear_pieces"] = int(len(hit))
            info["removed_by_tears_px"] = int(r.sum())
            m &= ~r
    return m, info
