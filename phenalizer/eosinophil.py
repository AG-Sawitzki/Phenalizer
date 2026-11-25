"""Eosinophil dark-zone detector (TopGut).

Eosinophils in the TopGut slides show a thin dark rim around a bright cell: in most of the 101 marker
channels the background subtraction clips the rim pixels to exactly 0. This module finds those rims in a
region TIFF and merges them into candidate cells. Not used by notebooks 01-04.

Background and the feasibility test: D:/PCF/Processing/Phenalizer/eosinophil_test/results/README.md.
Tool: tools/eosinophil_scan.py.

Region TIFF: uint16, one page per channel, page k = channel k of channelnames.txt, page 0 = DAPI,
pages 1..101 = markers. Pages are read one at a time (memmap), never the whole stack.

Steps (every parameter is an argument; the defaults are the values of the feasibility test, variant zc_abs):

1. ``read_region``: per pixel the zero count (marker pages that are exactly 0) and the total (sum of the
   marker pages, uint32), plus DAPI and any pages asked for.
2. ``tissue_mask``: Otsu on smoothed log1p(total) + log1p(DAPI) at 8x binning.
3. ``edge_distance``: distance to the tissue edge (computed at 4x binning); < ``nogo_px`` = no-go zone.
4. ``dark_objects``: hysteresis on the zero count (35 / 55) inside the tissue, 8-connected objects.
5. ``classify_objects``: noise / speck / dim_tissue / rim / dark_other.
6. ``merge_rims``: rims within 20 px (single linkage) = one candidate cell.
7. Marker readout: ``disk_means`` at candidates, ``bright_controls`` and ``tissue_reference``.
"""
import numpy as np
from scipy import ndimage as ndi

N_MARKER_PAGES = 101
DAPI_PAGE = 0
# TopGut channel order (channelnames.txt); page = index in that file
MARKER_PAGES = {"Galectin-10": 59, "Siglec-8": 29, "MPO": 88, "CD117": 91, "CD16": 39, "CD45": 15}

CLASSES = ("noise", "speck", "dim_tissue", "rim", "dark_other")


def read_region(path, keep_pages=(), n_marker_pages=N_MARKER_PAGES, verbose=False):
    """Stream a region TIFF page by page.

    Returns a dict with ``total`` (uint32, sum of pages 1..n_marker_pages), ``zero_count`` (uint8, how many
    of those pages are exactly 0), ``dapi`` (page 0) and ``pages`` ({page: array} for ``keep_pages``).
    """
    import tifffile

    with tifffile.TiffFile(path) as tf:
        n_pages = len(tf.pages)
        shape, dtype = tf.pages[0].shape, tf.pages[0].dtype
    if n_pages < n_marker_pages + 1:
        raise ValueError(f"{path}: {n_pages} pages, expected at least {n_marker_pages + 1} (DAPI + markers)")
    if dtype != np.uint16:
        raise ValueError(f"{path}: pages are {dtype}, expected uint16")
    keep = set(int(k) for k in keep_pages)
    total = np.zeros(shape, np.uint32)
    zero_count = np.zeros(shape, np.uint8)
    pages = {}
    dapi = np.array(tifffile.memmap(path, page=DAPI_PAGE, mode="r"))
    if DAPI_PAGE in keep:
        pages[DAPI_PAGE] = dapi
    for k in range(1, n_marker_pages + 1):
        a = np.array(tifffile.memmap(path, page=k, mode="r"))   # one read of ~50 MB
        total += a
        zero_count += a == 0
        if k in keep:
            pages[k] = a
        if verbose and k % 20 == 0:
            print(f"  page {k}/{n_marker_pages}", flush=True)
    for k in keep - set(pages):
        pages[k] = np.array(tifffile.memmap(path, page=k, mode="r"))
    return dict(total=total, zero_count=zero_count, dapi=dapi, pages=pages)


def tissue_mask(total, dapi, bin=8, sigma=4, closing_iterations=3, min_part_frac=0.02):
    """Tissue mask: Otsu on smoothed log1p(total) + log1p(DAPI) at ``bin``x binning, closed, holes filled,
    parts smaller than ``min_part_frac`` of the mask removed, upsampled to full size."""
    from skimage.filters import threshold_otsu

    H, W = dapi.shape
    h, w = H // bin, W // bin
    t = total[: h * bin, : w * bin].astype(np.float32).reshape(h, bin, w, bin).mean((1, 3))
    d = dapi[: h * bin, : w * bin].astype(np.float32).reshape(h, bin, w, bin).mean((1, 3))
    x = ndi.gaussian_filter(np.log1p(t) + np.log1p(d), sigma)
    m = x > threshold_otsu(x)
    m = ndi.binary_fill_holes(ndi.binary_closing(m, iterations=closing_iterations))
    lab, n = ndi.label(m)
    if n:
        sizes = ndi.sum(m, lab, range(1, n + 1))
        m = np.isin(lab, 1 + np.flatnonzero(sizes > min_part_frac * m.sum()))
    full = np.zeros((H, W), bool)
    full[: h * bin, : w * bin] = np.repeat(np.repeat(m, bin, 0), bin, 1)
    return full


def edge_distance(tissue, bin=4):
    """Distance in full-resolution px from each tissue pixel to the tissue edge (0 outside the tissue).
    Computed at ``bin``x binning. The image border does not count as an edge."""
    H, W = tissue.shape
    d = ndi.distance_transform_edt(tissue[::bin, ::bin]).astype(np.float32) * bin
    return np.repeat(np.repeat(d, bin, 0), bin, 1)[:H, :W]


def dark_objects(zero_count, tissue, low=35, high=55):
    """Hysteresis on the zero count (pixels >= ``low`` connected to a pixel >= ``high``) inside the tissue.
    Returns the 8-connected label image and the number of objects."""
    from skimage.filters import apply_hysteresis_threshold

    m = apply_hysteresis_threshold(zero_count.astype(np.float32), low - 0.5, high - 0.5) & tissue
    return ndi.label(m, structure=np.ones((3, 3), int))


def classify_objects(labels, total, zero_count, edge, bright_cut=60000, bright_px=8, noise_max_area=4,
                     speck_max_area=12, speck_max_box=4, rim_min_area=12, rim_max_area=600,
                     rim_max_half_width=4, nogo_px=150):
    """Class of every dark object, in this order:

    - noise: area <= ``noise_max_area`` unless the box is 3x3 (dropped, not returned)
    - speck: area <= ``speck_max_area`` and box <= ``speck_max_box`` (the 3x3 instrument artifact)
    - dim_tissue: area > ``rim_max_area`` or largest distance-transform value > ``rim_max_half_width``
    - rim: area >= ``rim_min_area`` and max of ``total`` within ``bright_px`` >= ``bright_cut``
    - dark_other: everything else

    Returns a pandas DataFrame, one row per object (noise left out).
    """
    import pandas as pd

    H, W = labels.shape
    b = bright_px
    rows = []
    for k, sl in enumerate(ndi.find_objects(labels)):
        if sl is None:
            continue
        y0, y1 = max(0, sl[0].start - b), min(H, sl[0].stop + b)
        x0, x1 = max(0, sl[1].start - b), min(W, sl[1].stop + b)
        o = labels[y0:y1, x0:x1] == k + 1
        area = int(o.sum())
        bh, bw = sl[0].stop - sl[0].start, sl[1].stop - sl[1].start
        if area <= noise_max_area and not (bh == bw == 3):
            continue
        half_width = float(ndi.distance_transform_edt(np.pad(o, 1))[1:-1, 1:-1].max())
        near = ndi.binary_dilation(o, iterations=b)
        near_max = int(total[y0:y1, x0:x1][near].max())
        if area <= speck_max_area and max(bh, bw) <= speck_max_box:
            cls = "speck"
        elif area > rim_max_area or half_width > rim_max_half_width:
            cls = "dim_tissue"
        elif area >= rim_min_area and near_max >= bright_cut:
            cls = "rim"
        else:
            cls = "dark_other"
        yy, xx = np.nonzero(o)
        cy, cx = float(yy.mean() + y0), float(xx.mean() + x0)
        d = float(edge[int(cy), int(cx)])
        # the bright cell next to the rim: bright pixels within bright_px (the rim is a crescent beside it)
        by, bx = np.nonzero(near & ~o & (total[y0:y1, x0:x1] >= bright_cut))
        rows.append(dict(object=k + 1, x=round(cx, 1), y=round(cy, 1), area=area, bbox_h=bh, bbox_w=bw,
                         half_width=half_width, max_zc=int(zero_count[y0:y1, x0:x1][o].max()),
                         near_max_total=near_max, edge_dist=round(d), zone="nogo" if d < nogo_px else "inner",
                         cls=cls, n_bright=len(by),
                         bright_x=round(float(bx.mean() + x0), 1) if len(bx) else np.nan,
                         bright_y=round(float(by.mean() + y0), 1) if len(by) else np.nan))
    cols = ["object", "x", "y", "area", "bbox_h", "bbox_w", "half_width", "max_zc", "near_max_total",
            "edge_dist", "zone", "cls", "n_bright", "bright_x", "bright_y"]
    return pd.DataFrame(rows, columns=cols)


def merge_rims(objects, link_px=20, nogo_px=150):
    """Merge rims into candidate cells (single linkage at ``link_px``). Centroid weighted by rim area; the
    zone is no-go if the smallest edge distance among the rims is < ``nogo_px``. ``cell_x``, ``cell_y``: centroid
    of the bright pixels (>= bright cut) within reach of the rims, i.e. the cell beside the crescent-shaped rims;
    this is the point exported to QuPath."""
    import pandas as pd
    from scipy.cluster.hierarchy import fcluster, linkage

    cols = ["candidate", "x", "y", "cell_x", "cell_y", "n_rims", "rim_area", "max_zc", "near_max_total",
            "edge_dist", "zone"]
    rims = objects[objects["cls"] == "rim"].reset_index(drop=True)
    if rims.empty:
        return pd.DataFrame(columns=cols)
    xy = rims[["x", "y"]].to_numpy(float)
    group = fcluster(linkage(xy, "single"), t=link_px, criterion="distance") if len(xy) > 1 else np.array([1])
    rows = []
    for g in np.unique(group):
        r = rims[group == g]
        a = r["area"].to_numpy(float)
        ed = float(r["edge_dist"].min())
        nb = r["n_bright"].to_numpy(float)
        cell_x = float((r["bright_x"].fillna(0) * nb).sum() / nb.sum()) if nb.sum() else np.nan
        cell_y = float((r["bright_y"].fillna(0) * nb).sum() / nb.sum()) if nb.sum() else np.nan
        rows.append(dict(x=round(float((r["x"] * a).sum() / a.sum()), 1), y=round(float((r["y"] * a).sum() / a.sum()), 1),
                         cell_x=round(cell_x, 1), cell_y=round(cell_y, 1), n_rims=len(r), rim_area=int(a.sum()), max_zc=int(r["max_zc"].max()),
                         near_max_total=int(r["near_max_total"].max()), edge_dist=ed,
                         zone="nogo" if ed < nogo_px else "inner"))
    out = pd.DataFrame(rows).sort_values(["y", "x"]).reset_index(drop=True)
    out.insert(0, "candidate", np.arange(1, len(out) + 1))
    return out[cols]


def _disk(r):
    yy, xx = np.mgrid[-r: r + 1, -r: r + 1]
    return yy ** 2 + xx ** 2 <= r * r


def disk_means(img, x, y, radius=6):
    """Mean of ``img`` in a disk of ``radius`` px around each point (x, y); the disk is cut at the border."""
    disk = _disk(radius)
    H, W = img.shape
    out = np.full(len(x), np.nan)
    for i, (xi, yi) in enumerate(zip(np.rint(x).astype(int), np.rint(y).astype(int))):
        y0, y1, x0, x1 = yi - radius, yi + radius + 1, xi - radius, xi + radius + 1
        m = disk[max(0, -y0): disk.shape[0] - max(0, y1 - H), max(0, -x0): disk.shape[1] - max(0, x1 - W)]
        win = img[max(0, y0): min(H, y1), max(0, x0): min(W, x1)]
        if m.any():
            out[i] = float(win[m].mean())
    return out


def inner_zone(tissue, edge, nogo_px=150):
    return tissue & (edge >= nogo_px)


def bright_controls(total, inner, cand_x, cand_y, bright_cut=60000, min_dist_px=40, peak_spacing_px=10,
                    max_n=200, seed=0):
    """Bright spots without a rim, as controls: local maxima of ``total`` >= ``bright_cut`` (at least
    ``peak_spacing_px`` apart) in the inner zone and at least ``min_dist_px`` from every candidate. At most
    ``max_n``, picked at random (``seed``). Returns arrays x, y."""
    from scipy.spatial import cKDTree
    from skimage.feature import peak_local_max

    pk = peak_local_max(total, min_distance=peak_spacing_px, threshold_abs=bright_cut,
                        labels=inner.astype(np.uint8), exclude_border=False)
    if len(pk) and len(cand_x):
        d, _ = cKDTree(np.column_stack([cand_x, cand_y])).query(pk[:, ::-1])
        pk = pk[d >= min_dist_px]
    if len(pk) > max_n:
        pk = pk[np.sort(np.random.default_rng(seed).choice(len(pk), max_n, replace=False))]
    return pk[:, 1].astype(float), pk[:, 0].astype(float)


def tissue_reference(img, inner, radius=6, n=20000, seed=0):
    """Disk means of ``img`` at ``n`` random inner-zone pixels: the reference for "above tissue P95"."""
    ys, xs = np.nonzero(inner[::2, ::2])
    if not len(ys):
        return np.array([])
    pick = np.random.default_rng(seed).choice(len(ys), min(n, len(ys)), replace=False)
    return disk_means(img, xs[pick] * 2, ys[pick] * 2, radius)


def mask_labels(masks, x, y, radius=10):
    """Mesmer label under each point, and the label covering most pixels within ``radius`` px (0 = none)."""
    disk = _disk(radius)
    H, W = masks.shape
    under, near = np.zeros(len(x), np.int64), np.zeros(len(x), np.int64)
    for i, (xi, yi) in enumerate(zip(np.rint(x).astype(int), np.rint(y).astype(int))):
        if 0 <= yi < H and 0 <= xi < W:
            under[i] = masks[yi, xi]
        y0, y1, x0, x1 = yi - radius, yi + radius + 1, xi - radius, xi + radius + 1
        m = disk[max(0, -y0): disk.shape[0] - max(0, y1 - H), max(0, -x0): disk.shape[1] - max(0, x1 - W)]
        v = masks[max(0, y0): min(H, y1), max(0, x0): min(W, x1)][m]
        v = v[v > 0]
        if len(v):
            lab, cnt = np.unique(v, return_counts=True)
            near[i] = lab[np.argmax(cnt)]
    return under, near


def detect(total, zero_count, dapi, tissue_params=None, low=35, high=55, nogo_px=150, link_px=20,
           **class_params):
    """Steps 2-6 in one call. Returns dict(tissue, edge, labels, objects, candidates)."""
    tissue = tissue_mask(total, dapi, **(tissue_params or {}))
    edge = edge_distance(tissue)
    labels, _ = dark_objects(zero_count, tissue, low, high)
    objects = classify_objects(labels, total, zero_count, edge, nogo_px=nogo_px, **class_params)
    candidates = merge_rims(objects, link_px, nogo_px)
    return dict(tissue=tissue, edge=edge, labels=labels, objects=objects, candidates=candidates)
