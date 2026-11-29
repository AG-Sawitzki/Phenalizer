"""Marker separation: where is positive / negative separation lost, antibody (pixel level) or segmentation /
per-cell feature (cell level)?

Pixel level does not depend on the segmentation. Cell level depends on the cell masks: on rough masks it is a
lower bound of what the antibody allows. The measures are for comparing feature variants and mask qualities,
not for fixing thresholds.

Measures of one distribution (asinh(raw / cf)), from a two-component 1D Gaussian mixture (own EM on a fine histogram, no sklearn):
- Ashman's D = sqrt(2) |mu_pos - mu_neg| / sqrt(sd_pos² + sd_neg²) (> 2: clean separation);
- weight of the positive component (the one with the higher mean);
- bimodality coefficient BC = (g² + 1) / (k + 3 (n-1)² / ((n-2)(n-3))) (g skewness, k excess kurtosis; normal 1/3,
  > 5/9 suggests two modes);
- valley depth: 1 - density at the valley / lower of the two peaks (smoothed histogram; 0 = no valley);
- positive / negative median against the glass, in glass-MAD units (median based).
Exact zeros are counted (``zero_share``) and left out of the fit. A fit with a component below ``MIN_WEIGHT`` of
the values or narrower than ``MIN_SD`` is flagged ``degenerate`` (a tail or spike, D is then meaningless).

Per-cell feature variants (``VARIANTS``), from a label mask and the raw channel image:
``mean`` (whole cell, as SPACEc), ``erode1`` / ``erode2`` (without the outer 1 / 2 px), ``core`` (inner half by
the distance to the cell edge), ``ring`` (outer 2 px), ``median``, ``p90``. Means and quantiles of the raw values;
asinh afterwards (as the pipeline does with the SPACEc means).

Needs numpy, scipy; no SPACEc.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy import stats

CF = 150.0
VARIANTS = ("mean", "erode1", "erode2", "core", "ring", "median", "p90")
MIN_WEIGHT = 0.01     # a component below 1 % of the values, ...
MIN_SD = 0.01         # ... or narrower than 0.01 asinh units, is a tail / spike, not a population: fit flagged
MEASURES = ("n", "zero_share", "degenerate", "w_min", "ashman_d", "w_pos", "bc", "valley", "threshold", "mu_neg", "mu_pos", "sd_neg", "sd_pos",
            "converged", "neg_median_gu", "pos_median_gu", "glass_median", "glass_mad")


def asinh(x, cf=CF):
    return np.arcsinh(np.asarray(x, np.float64) / cf)


# --------------------------------------------------------------------------------------------- mixture

def _em(v, c, mu, sd, w, n_iter, tol, floor):
    """EM on values ``v`` with weights ``c`` (histogram bin centres and counts)."""
    mu, sd, w = np.array(mu, float), np.array(sd, float), np.array(w, float)
    tot = c.sum()
    prev = -np.inf
    ll = -np.inf
    conv = False
    for _ in range(n_iter):
        lp = np.log(w) - np.log(sd) - 0.5 * ((v[:, None] - mu) / sd) ** 2
        lse = np.logaddexp(lp[:, 0], lp[:, 1])
        r = np.exp(lp - lse[:, None]) * c[:, None]
        ll = float((lse * c).sum() / tot)
        nk = r.sum(0) + 1e-12
        w = np.clip(nk / tot, 1e-6, 1 - 1e-6)
        mu = (r * v[:, None]).sum(0) / nk
        sd = np.sqrt(np.maximum((r * (v[:, None] - mu) ** 2).sum(0) / nk, floor))
        if abs(ll - prev) < tol:
            conv = True
            break
        prev = ll
    return mu, sd, w, ll, conv


def _weighted_quantile(v, c, q):
    cs = np.cumsum(c) / c.sum()
    return np.interp(q, cs, v)


def gmm2(values, bins=4096, n_iter=1000, tol=1e-8, max_n=None, seed=0):
    """Two-component 1D Gaussian mixture, fitted by EM on a fine histogram of all values (``bins`` bins between the
    0.001 % and 99.999 % quantiles; values outside go to the edge bins). Best of three starts (quantile pairs
    25/75, 50/95, 80/99.5, so a small positive component is found too). ``max_n``: optional random subsample.
    Returns dict mu_neg, mu_pos, sd_neg, sd_pos, w_pos, n, converged, loglik."""
    v = np.asarray(values, np.float64)
    v = v[np.isfinite(v)]
    n = len(v)
    out = dict(n=n, mu_neg=np.nan, mu_pos=np.nan, sd_neg=np.nan, sd_pos=np.nan, w_pos=np.nan, converged=False,
               loglik=np.nan)
    if n < 50 or np.ptp(v) == 0:
        return out
    if max_n and n > max_n:
        v = np.random.default_rng(seed).choice(v, max_n, replace=False)
    lo, hi = np.quantile(v, [1e-5, 1 - 1e-5])
    if hi <= lo:
        lo, hi = v.min(), v.max()
    cnt, e = np.histogram(np.clip(v, lo, hi), bins=bins, range=(lo, hi))
    ctr = 0.5 * (e[:-1] + e[1:])
    keep = cnt > 0
    ctr, cnt = ctr[keep], cnt[keep].astype(float)
    s = float(np.sqrt(np.average((ctr - np.average(ctr, weights=cnt)) ** 2, weights=cnt)))
    floor = max((1e-3 * s) ** 2, (e[1] - e[0]) ** 2) + 1e-12
    best = None
    for qa, qb, wb in ((0.25, 0.75, 0.5), (0.5, 0.95, 0.1), (0.8, 0.995, 0.02)):
        a, b = _weighted_quantile(ctr, cnt, [qa, qb])
        if b <= a:
            continue
        fit = _em(ctr, cnt, (a, b), (s / 2, s / 2), (1 - wb, wb), n_iter, tol, floor)
        if best is None or fit[3] > best[3]:
            best = fit
    if best is None:
        return out
    mu, sd, w, ll, conv = best
    i, j = (0, 1) if mu[0] <= mu[1] else (1, 0)
    out.update(mu_neg=float(mu[i]), mu_pos=float(mu[j]), sd_neg=float(sd[i]), sd_pos=float(sd[j]),
               w_pos=float(w[j]), converged=bool(conv), loglik=ll)
    return out


def ashman_d(fit):
    return float(np.sqrt(2) * abs(fit["mu_pos"] - fit["mu_neg"]) / np.sqrt(fit["sd_pos"] ** 2 + fit["sd_neg"] ** 2))


def gmm_threshold(fit, n_grid=2001):
    """Where the weighted densities of the two components are equal, between the means (midpoint if they never
    cross there)."""
    m1, m2 = fit["mu_neg"], fit["mu_pos"]
    if not np.isfinite(m1) or not np.isfinite(m2):
        return np.nan
    if m2 <= m1:
        return float(m1)
    x = np.linspace(m1, m2, n_grid)
    d = (np.log(fit["w_pos"]) - np.log(fit["sd_pos"]) - 0.5 * ((x - m2) / fit["sd_pos"]) ** 2
         - np.log(1 - fit["w_pos"]) + np.log(fit["sd_neg"]) + 0.5 * ((x - m1) / fit["sd_neg"]) ** 2)
    k = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
    if len(k):
        i = k[-1]
        return float(x[i] - d[i] * (x[i + 1] - x[i]) / (d[i + 1] - d[i]))
    return float(0.5 * (m1 + m2))


def bimodality_coefficient(values, max_n=1_000_000, seed=0):
    v = np.asarray(values, np.float64)
    v = v[np.isfinite(v)]
    n = len(v)
    if n < 10 or np.ptp(v) == 0:
        return np.nan
    if n > max_n:
        v = np.random.default_rng(seed).choice(v, max_n, replace=False)
        n = max_n
    g = stats.skew(v, bias=False)
    k = stats.kurtosis(v, fisher=True, bias=False)
    return float((g ** 2 + 1) / (k + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3))))


def smoothed_histogram(values, bins=128, smooth_bins=1.5, lo_q=0.001, hi_q=0.999):
    v = np.asarray(values, np.float64)
    v = v[np.isfinite(v)]
    lo, hi = np.quantile(v, [lo_q, hi_q]) if len(v) else (0.0, 1.0)
    if hi <= lo:
        hi = lo + 1e-6
    h, e = np.histogram(v, bins=bins, range=(lo, hi), density=True)
    if smooth_bins:
        h = ndi.gaussian_filter1d(h.astype(float), smooth_bins, mode="constant")
    return h, 0.5 * (e[:-1] + e[1:])


def valley_depth(values, threshold, bins=128):
    """1 - (lowest smoothed density between the two peaks) / (lower peak); the peaks are the density maxima left
    and right of ``threshold``. 0 when the right side has no peak of its own (a tail)."""
    if not np.isfinite(threshold):
        return np.nan
    h, c = smoothed_histogram(values, bins)
    left, right = c < threshold, c >= threshold
    if not left.any() or not right.any():
        return 0.0
    il = int(np.flatnonzero(left)[np.argmax(h[left])])
    ir = int(np.flatnonzero(right)[np.argmax(h[right])])
    low = min(h[il], h[ir])
    if low <= 0:
        return 0.0
    valley = h[il:ir + 1].min()
    return float(max(0.0, 1.0 - valley / low))


def robust_center(values):
    v = np.asarray(values, np.float64)
    v = v[np.isfinite(v)]
    if not len(v):
        return np.nan, np.nan
    med = float(np.median(v))
    return med, float(1.4826 * np.median(np.abs(v - med)))


def separation_measures(values, glass=None, seed=0, max_n=None):
    """All measures of one distribution (see module doc). ``glass``: values of the same channel on glass (for the
    medians in glass-MAD units)."""
    v = np.asarray(values, np.float64)
    v = v[np.isfinite(v)]
    n_all = len(v)
    zero = float((v == 0).mean()) if n_all else np.nan
    v = v[v != 0]                       # exact zeros (raw 0: clipped / zeroed tiles) would form a spike component
    fit = gmm2(v, max_n=max_n, seed=seed)
    out = {k: np.nan for k in MEASURES}
    out.update(n=n_all, zero_share=zero, converged=fit["converged"], degenerate=True)
    if not np.isfinite(fit["mu_neg"]):
        return out
    thr = gmm_threshold(fit)
    w_min = min(fit["w_pos"], 1 - fit["w_pos"])
    out.update(w_min=w_min, degenerate=bool(w_min < MIN_WEIGHT or min(fit["sd_neg"], fit["sd_pos"]) < MIN_SD))
    out.update(ashman_d=ashman_d(fit), w_pos=fit["w_pos"], threshold=thr, mu_neg=fit["mu_neg"],
               mu_pos=fit["mu_pos"], sd_neg=fit["sd_neg"], sd_pos=fit["sd_pos"],
               bc=bimodality_coefficient(v, seed=seed), valley=valley_depth(v, thr))
    if glass is not None:
        gm, gs = robust_center(glass)
        out.update(glass_median=gm, glass_mad=gs)
        if gs and np.isfinite(gs):
            pos, neg = v[v > thr], v[v <= thr]
            if len(pos):
                out["pos_median_gu"] = (float(np.median(pos)) - gm) / gs
            if len(neg):
                out["neg_median_gu"] = (float(np.median(neg)) - gm) / gs
    return out


# --------------------------------------------------------------------------------------------- cells

class CellGeometry:
    """Pixel bookkeeping of a label mask (0 = no cell) for the per-cell feature variants.

    ``labels`` (cell ids), ``y``, ``x`` (centroid, pixel-index convention like SPACEc), ``area_px``; ``depth`` per
    cell pixel: Euclidean distance (px) to the nearest pixel that is on a cell edge (a 4-neighbour with another
    label or no cell; the edge pixels themselves have depth 0)."""

    def __init__(self, label_mask):
        lab = np.asarray(label_mask)
        if lab.ndim != 2:
            raise ValueError("label mask must be 2D")
        self.shape = lab.shape
        pad = np.pad(lab, 1)
        c = pad[1:-1, 1:-1]
        edge = (c > 0) & ((pad[:-2, 1:-1] != c) | (pad[2:, 1:-1] != c) | (pad[1:-1, :-2] != c) | (pad[1:-1, 2:] != c))
        depth = ndi.distance_transform_edt((c > 0) & ~edge).astype(np.float32)
        del pad, edge
        flat = lab.ravel()
        idx = np.flatnonzero(flat)
        lv = flat[idx]
        order = np.argsort(lv, kind="stable")
        self.idx = idx[order]
        lv = lv[order]
        self.labels, self.start, self.count = np.unique(lv, return_index=True, return_counts=True)
        self.n = len(self.labels)
        self.inv = np.repeat(np.arange(self.n), self.count)
        self.depth = depth.ravel()[self.idx]
        del depth
        w = self.shape[1]
        cnt = np.maximum(self.count, 1).astype(float)
        self.y = np.bincount(self.inv, weights=(self.idx // w).astype(float), minlength=self.n) / cnt
        self.x = np.bincount(self.inv, weights=(self.idx % w).astype(float), minlength=self.n) / cnt
        self.area_px = self.count.astype(np.int64)
        maxd = np.maximum.reduceat(self.depth, self.start) if self.n else np.zeros(0, np.float32)
        self.max_depth = maxd
        self.select = {"erode1": self.depth >= 1, "erode2": self.depth >= 2,
                       "core": self.depth >= 0.5 * maxd[self.inv], "ring": self.depth < 2}
        self.n_px = {"mean": self.area_px, "median": self.area_px, "p90": self.area_px}
        for k, s in self.select.items():
            self.n_px[k] = np.bincount(self.inv, weights=s, minlength=self.n).astype(np.int64)

    def features(self, channel, variants=VARIANTS):
        """Raw per-cell values of one channel image (same shape as the mask): dict variant -> (n,) float64
        (NaN where the variant has no pixels)."""
        img = np.asarray(channel)
        if img.shape != self.shape:
            raise ValueError(f"channel {img.shape} != mask {self.shape}")
        raw = img.ravel()[self.idx]
        rf = raw.astype(np.float64)
        out = {}
        with np.errstate(invalid="ignore", divide="ignore"):
            if "mean" in variants:
                out["mean"] = np.bincount(self.inv, weights=rf, minlength=self.n) / self.area_px
            for k, s in self.select.items():
                if k in variants:
                    out[k] = np.bincount(self.inv, weights=rf * s, minlength=self.n) / self.n_px[k]
        qs = [(k, q) for k, q in (("median", 0.5), ("p90", 0.9)) if k in variants]
        if qs:
            sv = self._sorted_within(raw)
            for k, q in qs:
                pos = self.start + q * (self.count - 1)
                lo = np.floor(pos).astype(np.int64)
                hi = np.minimum(lo + 1, self.start + self.count - 1)
                f = pos - lo
                out[k] = sv[lo] * (1 - f) + sv[hi] * f
        return {k: out[k] for k in variants}

    def _sorted_within(self, raw):
        """Values sorted within each cell (cells stay in order)."""
        if raw.dtype.kind in "u" and raw.dtype.itemsize <= 4:
            key = (self.inv.astype(np.uint64) << np.uint64(32)) | raw.astype(np.uint64)
            key.sort()
            return (key & np.uint64(0xFFFFFFFF)).astype(np.float64)
        o = np.lexsort((raw, self.inv))
        return raw[o].astype(np.float64)

    def touching(self, label_mask):
        """Pairs (i, j) of cell indices whose masks share an edge (4-neighbourhood), i < j, unique."""
        lab = np.asarray(label_mask)
        pairs = []
        for a, b in ((lab[:, :-1], lab[:, 1:]), (lab[:-1, :], lab[1:, :])):
            m = (a != b) & (a > 0) & (b > 0)
            pairs.append(np.column_stack([a[m], b[m]]))
        p = np.concatenate(pairs) if pairs else np.zeros((0, 2), lab.dtype)
        if not len(p):
            return np.zeros((0, 2), np.int64)
        p = np.unique(np.sort(p, axis=1), axis=0)
        return np.searchsorted(self.labels, p).astype(np.int64)


# --------------------------------------------------------------------------------------------- neighbours

def touches(edges, flag, n=None):
    """Bool per node: has at least one neighbour (over ``edges``, (m, 2)) with ``flag`` True."""
    flag = np.asarray(flag, bool)
    n = len(flag) if n is None else n
    out = np.zeros(n, bool)
    if len(edges):
        e = np.asarray(edges)
        out[e[flag[e[:, 0]], 1]] = True
        out[e[flag[e[:, 1]], 0]] = True
    return out


def _share(a, b):
    a = np.asarray(a, bool)
    return float((a & b).sum() / a.sum()) if a.sum() else np.nan


def pair_stats(pos_a, pos_b, edges):
    """Double positives of a marker pair and their contacts over ``edges`` (Delaunay, cut).

    contact = the cell has a neighbour single-positive for A or for B. Where one marker fills a tissue compartment
    (e.g. epithelium) almost every cell there touches its single positives, so ``dp_contact_share`` is then high by
    layout alone; the side-specific readouts are the fair comparison: ``dp_touch_spb`` (DP touching a B-only cell)
    against ``spa_touch_spb`` (A-only cells touching a B-only cell), and ``dp_touch_spa`` against ``spb_touch_spa``.
    DP from B spilling into A cells: ``dp_touch_spb`` > ``spa_touch_spb``. ``dp_contact_share`` (DP cells with
    contact) compares with ``spa_touch_spb`` / ``spb_touch_spa`` (single positives touching the other single
    positive): DP from spill-over / segmentation sit at such contacts far more than single positives do."""
    a, b = np.asarray(pos_a, bool), np.asarray(pos_b, bool)
    n = len(a)
    spa, spb, dp = a & ~b, b & ~a, a & b
    t_a, t_b = touches(edges, spa, n), touches(edges, spb, n)
    contact = t_a | t_b
    na, nb, nd = int(a.sum()), int(b.sum()), int(dp.sum())
    exp = na * nb / n if n else np.nan
    return dict(n=n, n_a=na, n_b=nb, n_dp=nd, frac_a=na / n if n else np.nan, frac_b=nb / n if n else np.nan,
                dp_rate=nd / n if n else np.nan, dp_of_a=nd / na if na else np.nan, dp_of_b=nd / nb if nb else np.nan,
                dp_expected=exp, dp_obs_over_exp=nd / exp if exp else np.nan,
                n_dp_contact=int((dp & contact).sum()), dp_contact_share=_share(dp, contact),
                spa_touch_spb=_share(spa, t_b), spb_touch_spa=_share(spb, t_a),
                dp_touch_spb=_share(dp, t_b), dp_touch_spa=_share(dp, t_a),
                dp_rate_contact=float(dp[contact].mean()) if contact.any() else np.nan,
                dp_rate_nocontact=float(dp[~contact].mean()) if (~contact).any() else np.nan)


def spill_in(values, pos, adjacency, ring=None, core=None):
    """Median of the marker in negative cells touching a positive cell minus in negative cells touching none,
    absolute and as a fraction of the gap (median positive - median negative). Medians, not means.

    Touching cells often share the type (epithelium next to epithelium), which raises this index without any
    spill. With ``ring`` and ``core`` (the same marker, ring and core variant) also the median ring - core of the
    negative cells, touching vs free (``ring_core_diff``): spill-over from a neighbour raises the rim of a cell
    more than its centre; weak expression of its own raises both."""
    v = np.asarray(values, np.float64)
    pos = np.asarray(pos, bool)
    neg = ~pos & np.isfinite(v)
    t = touches(adjacency, pos, len(v))
    nt, nf = neg & t, neg & ~t
    out = dict(n_neg_touch=int(nt.sum()), n_neg_free=int(nf.sum()), n_pos=int(pos.sum()),
               median_neg_touch=np.nan, median_neg_free=np.nan, spill_diff=np.nan, spill_index=np.nan,
               ring_core_touch=np.nan, ring_core_free=np.nan, ring_core_diff=np.nan)
    if nt.any() and nf.any() and pos.any():
        mt, mf = float(np.median(v[nt])), float(np.median(v[nf]))
        gap = float(np.median(v[pos & np.isfinite(v)])) - float(np.median(v[neg]))
        out.update(median_neg_touch=mt, median_neg_free=mf, spill_diff=mt - mf,
                   spill_index=(mt - mf) / gap if gap > 0 else np.nan)
        if ring is not None and core is not None:
            rc = np.asarray(ring, np.float64) - np.asarray(core, np.float64)
            a, b = rc[nt & np.isfinite(rc)], rc[nf & np.isfinite(rc)]
            if len(a) and len(b):
                out.update(ring_core_touch=float(np.median(a)), ring_core_free=float(np.median(b)),
                           ring_core_diff=float(np.median(a) - np.median(b)))
    return out


# --------------------------------------------------------------------------------------------- co-variation

def robust_z(M):
    """Column-wise (x - median) / (1.4826 MAD) of a (n, channels) matrix; NaN-aware."""
    M = np.asarray(M, np.float64)
    med = np.nanmedian(M, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(M - med), axis=0)
    return (M - med) / np.where(mad > 0, mad, np.nan)


def common_factor(Z, exclude=(), q=0.5):
    """Per row the median robust z over the columns not in ``exclude``: the signal that all channels share
    (cell / tissue density, thickness, autofluorescence). ``q`` < 0.5 takes a lower quantile instead (``q=0.25``:
    the "floor" factor; it moves only when more than 75 % of the channels rise together, so a lineage that is a
    large part of the panel does not enter it)."""
    keep = [j for j in range(Z.shape[1]) if j not in set(exclude)]
    if q == 0.5:
        return np.nanmedian(Z[:, keep], axis=1)
    return _row_nanquantile(Z[:, keep], q)


def _row_nanquantile(M, q):
    """Per-row quantile ignoring NaN (linear interpolation, as np.nanquantile; rows without values give NaN).
    Vectorised: np.nanquantile along axis 1 runs a Python loop over the rows."""
    S = np.sort(np.asarray(M, np.float64), axis=1)          # NaN sorts last
    k = np.isfinite(S).sum(axis=1)
    pos = q * np.maximum(k - 1, 0)
    lo = np.floor(pos).astype(np.int64)
    hi = np.minimum(lo + 1, np.maximum(k - 1, 0))
    r = np.arange(len(S))
    out = S[r, lo] + (pos - lo) * (S[r, hi] - S[r, lo])
    out[k == 0] = np.nan
    return out


def lineage_exclude(names, lineages, markers):
    """Column indices to leave out of the factor for ``markers``: the markers themselves and every channel that
    shares a lineage tag with one of them. ``lineages``: {channel: set of tags} (channels without tags share
    nothing)."""
    tags = set().union(*(lineages.get(m, set()) for m in markers))
    return tuple(j for j, c in enumerate(names) if c in markers or (lineages.get(c, set()) & tags))


def factor_residual(x, cf, n_bins=50, min_per_bin=20):
    """``x`` minus its median as a function of the common factor ``cf``: the medians of x in ``n_bins`` quantile
    bins of cf, linearly interpolated (constant beyond the outer bins). Median based, no linear model; NaN where
    x or cf is NaN."""
    x, cf = np.asarray(x, np.float64), np.asarray(cf, np.float64)
    out = np.full(len(x), np.nan)
    ok = np.isfinite(x) & np.isfinite(cf)
    if ok.sum() < max(2 * min_per_bin, 50):
        return out
    nb = int(max(2, min(n_bins, ok.sum() // min_per_bin)))
    edges = np.unique(np.quantile(cf[ok], np.linspace(0, 1, nb + 1)))
    if len(edges) < 3:
        out[ok] = x[ok] - np.median(x[ok])
        return out
    b = np.clip(np.searchsorted(edges, cf[ok], side="right") - 1, 0, len(edges) - 2)
    xo = x[ok]
    ctr, med = [], []
    for i in range(len(edges) - 1):
        m = b == i
        if m.any():
            ctr.append(float(np.median(cf[ok][m])))
            med.append(float(np.median(xo[m])))
    out[ok] = xo - np.interp(cf[ok], ctr, med)
    return out


def partial_spearman(x, y, z, n_max=50_000, seed=0):
    """Spearman correlation of x and y and its partial version given z (from the three rank correlations).
    Returns (rho, rho_partial, rho_xz, rho_yz)."""
    x, y, z = (np.asarray(a, np.float64) for a in (x, y, z))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    x, y, z = x[ok], y[ok], z[ok]
    if len(x) < 50:
        return (np.nan,) * 4
    if len(x) > n_max:
        i = np.random.default_rng(seed).choice(len(x), n_max, replace=False)
        x, y, z = x[i], y[i], z[i]
    r = np.corrcoef(np.vstack([stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)]))
    rxy, rxz, ryz = r[0, 1], r[0, 2], r[1, 2]
    den = np.sqrt(max((1 - rxz ** 2) * (1 - ryz ** 2), 0.0))
    return float(rxy), float((rxy - rxz * ryz) / den) if den > 0 else np.nan, float(rxz), float(ryz)


# --------------------------------------------------------------------------------------------- mask quality

def mask_quality(area_px, px_um, dapi_p90=None, dapi_threshold=None, small_um2=25.0, large_um2=400.0):
    """Simple numbers of a segmentation, comparable across mask types: cell area quantiles (µm²), share of very
    small / very large cells, share without a DAPI-bright core (fewer than 10 % of the cell's pixels above the
    pixel-level DAPI threshold, i.e. the cell's DAPI p90 below it)."""
    a = np.asarray(area_px, float) * px_um ** 2
    q = np.quantile(a, [0.05, 0.25, 0.5, 0.75, 0.95]) if len(a) else [np.nan] * 5
    out = dict(n_cells=len(a), area_um2_q05=q[0], area_um2_q25=q[1], area_um2_median=q[2], area_um2_q75=q[3],
               area_um2_q95=q[4], share_small=float((a < small_um2).mean()) if len(a) else np.nan,
               share_large=float((a > large_um2).mean()) if len(a) else np.nan, small_um2=small_um2,
               large_um2=large_um2)
    if dapi_p90 is not None and dapi_threshold is not None:
        d = np.asarray(dapi_p90, float)
        thr = np.broadcast_to(np.asarray(dapi_threshold, float), d.shape)
        out["share_no_dapi_core"] = float((d < thr).mean()) if len(d) else np.nan
    return out
