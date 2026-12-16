"""The membrane image Mesmer segments with: one recipe, one function.

Every 02 step builds the membrane image here: the membrane preview (02.1 / 02.2 setup cell and "preview all"),
the test segmentation of the preview region, the batch segmentation (``utils.batch_segment_pickle_plot_then_store``)
and tools/segment_regions.py. SPACEc's own ``combine_channels`` (a plain max projection) is replaced by
``utils.install_membrane_recipe`` before Mesmer runs, so SPACEc calls ``combine_membrane`` too.

The recipe is a segmentation version of settings.yaml (``Settings.membrane_recipe``):

    membrane:          {channel: [low percentile, high percentile, weight]}
                       per channel: clip to its own percentiles (0-100), scale to 0-1, times weight; then summed
    global_threshold:  [low, high]
                       the weighted sum: clip to its percentiles, given as fractions (0.990 = 99.0th percentile),
                       then scaled to 0-1. [0, 1] = no clipping, only scaling.

Nothing has a default: a missing global_threshold, a channel without values or a recipe channel missing from a
region's channel file stops. ``fingerprint`` (8 hex characters of the values) is printed by every step and written
into the preview figures and the segmentation record, so the same recipe can be recognised everywhere.
Numpy only (no SPACEc import): settings.py and the tests use it.
"""
import hashlib
import json
import numbers

import numpy as np

EPS = 1e-6


class MembraneRecipeError(ValueError):
    """The membrane recipe is incomplete or does not fit the image."""


def _number(v):
    return isinstance(v, numbers.Real) and not isinstance(v, bool)


def fingerprint(membrane, global_threshold):
    """8 hex characters of the recipe's values (channel order included: the sum is built in that order)."""
    payload = json.dumps([[[str(ch)] + [float(x) for x in v] for ch, v in membrane.items()],
                          [float(x) for x in global_threshold]])
    return hashlib.md5(payload.encode()).hexdigest()[:8]


def make_recipe(membrane, global_threshold, version=None, source=None):
    """Check the values and return the recipe dict: version, source, membrane, global_threshold, fingerprint."""
    where = f"{source}: segmentation version '{version}'" if source or version else "membrane recipe"
    if not membrane:
        raise MembraneRecipeError(f"{where}: no membrane channels (membrane: {{channel: [low, high, weight]}}).")
    clean = {}
    for ch, v in membrane.items():
        v = tuple(v) if isinstance(v, (list, tuple)) else (v,)
        if len(v) != 3 or not all(_number(x) for x in v):
            raise MembraneRecipeError(f"{where}, channel '{ch}': expected [low percentile, high percentile, weight], "
                                      f"got {list(v)}.")
        lo, hi, w = v
        if not 0 <= lo < hi <= 100:
            raise MembraneRecipeError(f"{where}, channel '{ch}': percentiles must satisfy 0 <= low < high <= 100, "
                                      f"got [{lo}, {hi}].")
        if w <= 0:
            raise MembraneRecipeError(f"{where}, channel '{ch}': weight must be > 0, got {w} "
                                      "(leave the channel out instead).")
        clean[str(ch)] = v
    if global_threshold is None:
        raise MembraneRecipeError(f"{where}: global_threshold is missing. Set it, e.g. [0.5, 0.990]; [0, 1] = no "
                                  "clipping of the combined signal.")
    g = tuple(global_threshold) if isinstance(global_threshold, (list, tuple)) else (global_threshold,)
    if len(g) != 2 or not all(_number(x) for x in g) or not 0 <= g[0] < g[1] <= 1:
        raise MembraneRecipeError(f"{where}: global_threshold must be [low, high] as fractions with "
                                  f"0 <= low < high <= 1 (0.990 = 99.0th percentile), got {global_threshold}.")
    return {"version": version, "source": None if source is None else str(source), "membrane": clean,
            "global_threshold": g, "fingerprint": fingerprint(clean, g)}


def recipe_lines(recipe):
    """The recipe as text lines (printed by every step, written into the preview figure)."""
    head = f"membrane recipe {recipe['fingerprint']}"
    if recipe.get("version"):
        head += f" (segmentation version {recipe['version']})"
    lines = [head]
    for ch, (lo, hi, w) in recipe["membrane"].items():
        lines.append(f"  {ch}: clip [{lo}, {hi}] %, weight {w}")
    lines.append(f"  global_threshold: [{recipe['global_threshold'][0]}, {recipe['global_threshold'][1]}]")
    return lines


def check_unchanged(recipe, settings):
    """Stop if settings.yaml (re-read by the caller with settings.reload()) no longer gives this recipe.

    Every 02 step after the membrane setup cell calls this, so nothing is segmented or previewed with values
    other than the ones the setup cell showed.
    """
    now = settings.membrane_recipe()
    if now["version"] != recipe["version"] or now["fingerprint"] != recipe["fingerprint"]:
        raise MembraneRecipeError(
            f"settings.yaml changed since the membrane setup cell: it showed recipe {recipe['fingerprint']} "
            f"(version {recipe['version']}), settings.yaml now gives {now['fingerprint']} (version {now['version']}). "
            "Re-run the membrane setup cell (and its preview) first.")
    return now


def image_md5(image):
    """md5 of an image's bytes: the preview's membrane image vs the one SPACEc hands to Mesmer."""
    a = np.ascontiguousarray(image)
    return hashlib.md5(a.tobytes() + str((a.dtype, a.shape)).encode()).hexdigest()


def combine_membrane(image_dict, recipe, verbose=True):
    """The membrane image of one region (float32, 0-1) from image_dict {channel: 2-D image}."""
    missing = [ch for ch in recipe["membrane"] if ch not in image_dict]
    if missing:
        raise MembraneRecipeError(f"membrane recipe {recipe['fingerprint']}: channel(s) {missing} not in this "
                                  f"region's channel file. Channels: {list(image_dict)}")
    channels = list(recipe["membrane"])
    out = np.zeros(image_dict[channels[0]].shape, dtype=np.float32)
    for ch in channels:
        p_low, p_high, weight = recipe["membrane"][ch]
        x = image_dict[ch].astype(np.float32)
        lo, hi = np.percentile(x, [p_low, p_high])
        x_clipped = np.clip(x, lo, hi)
        x_normalized = (x_clipped - lo) / (hi - lo + EPS)
        out += weight * x_normalized
        if verbose:
            print(f"  '{ch}': clipped [{lo:.1f}, {hi:.1f}], weight={weight:.2f}")
    lower_percentile, upper_percentile = (float(v) for v in recipe["global_threshold"])
    lower_clip, upper_clip = np.percentile(out, [lower_percentile * 100.0, upper_percentile * 100.0])
    out = np.clip(out, lower_clip, upper_clip)
    if upper_clip > lower_clip:
        out = (out - lower_clip) / (upper_clip - lower_clip + EPS)
    out = np.clip(out, 0, 1)
    if verbose:
        print(f"  combined: global_threshold ({lower_percentile:.4f}, {upper_percentile:.4f}) -> clip "
              f"[{lower_clip:.4f}, {upper_clip:.4f}] | recipe {recipe['fingerprint']}")
    return out
