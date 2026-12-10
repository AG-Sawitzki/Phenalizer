"""Per-region segmentation state: file names with the seg_model ID, the record, the up-to-date check.

One set of files per region, the segmenter ID (seg_model) in every name (decided 2026-12-01/02):

    segmentation_dir_02/<unique_region>__<seg_model>_features.csv
    pickle_dir/masks_<unique_region>__<seg_model>.npz      the Mesmer label image(s), exact (``load_masks``)
    pickle_dir/overlay_<unique_region>__<seg_model>.npz    the mask overlay, uint8 RGB at 1/OVERLAY_SCALE size
                                                           (``load_overlay`` returns it at full size)
    segmentation_dir_02/03_Mesmer_segmentation_masks/<unique_region>__<seg_model>_mask_overview.png (+ _mask_detail.png)
    segmentation_dir_02/_runner/<unique_region>.done.json      the record (RECORD_VERSION 2), written with the set
    segmentation_dir_02/_runner/<unique_region>.failed.json    the last failed attempt (removed by the next success)

A region is up to date only if its record matches all of: seg_model (metadata.csv, else segmentation.active), the
crop's identity (bytes, image shape, slide offset from <slide>_region_offsets.csv, sha256), the recipe fingerprint of
the seg_model's segmentation version, the sha256 of the slide's channelnames file, and nuclei_channel/diameter.
The crop sha256 comes from the extractor's <slide>_handover.csv when there is one (source "manifest"), else it is
computed once at segmentation time (source "computed"); a later check re-hashes only if size or mtime changed.

Stale crops (2026-12-10): if a slide has a manifest (<slide>_handover.csv), only the region TIFFs listed in it are
regions. Any other .tif of that slide is "stale" (reason: not in <manifest>), is never segmented and is listed by
02.1 / 02.2 / tools/segment_regions.py (``split_stale``). Slides without a manifest: every .tif, as before.

Writing (``commit_region``): the batch function writes into a staging folder (_runner/_staging/), the files are
renamed to their final names only when the region is complete, then the record is written, then every other set
of the region is deleted. A failure leaves the old set and record as they were (never used as a fallback: the
region is "failed" until it succeeds). Two complete sets of one region: stop and ask (``doubled``).

Slim files (2026-12-02): the old seg_output_<...>.pickle held the crop twice (img_ref + image_dict) next to the
masks, the overlay pickle float32 RGB: ~3.6 TB for TopGut. Now masks npz + half-size uint8 overlay npz (reg011:
0.35 + 1.4 MB instead of 1.65 GB + 150 MB). A version-2 set still in the pickle format is out of date (re-segment).

Legacy mode: a folder with old names (<unique_region>_features.csv ...), no version-2 record and no metadata
section in settings.yaml is read as before, with a warning naming the project (Pim_mainrun, ...). No migration.

Light on purpose (no SPACEc import): used by tools/segment_regions.py, notebooks 02.1/02.2/03.1, compare_runs.py.
"""
import glob
import hashlib
import json
import os
import re
import shutil
import time

SEP = "__"
RECORD_VERSION = 2
RUNNER_DIR = "_runner"
STAGING_DIR = "_staging"
MASK_SUBDIR = "03_Mesmer_segmentation_masks"
REQUIRED = ("features", "masks", "overlay", "mask_overview")
OPTIONAL = ("mask_detail",)
PICKLE_KINDS = ("seg_output", "overlay_pickle")       # the old format (legacy folders; version-2 sets before slim)
KINDS = REQUIRED + OPTIONAL + PICKLE_KINDS
OVERLAY_SCALE = 2                                     # overlay npz: 1/2 size in x and y

# states
UP_TO_DATE, TODO, OUT_OF_DATE, FAILED, PARTIAL, DOUBLED, LEGACY, STALE = (
    "up_to_date", "todo", "out_of_date", "failed", "partial", "doubled", "legacy", "stale")
STOP_STATES = (DOUBLED,)                  # the segmenter stops here (ask); 03.1 stops on everything but up_to_date


class SegStateError(RuntimeError):
    """A segmentation folder or region in a state that needs a decision (message says what)."""


# ------------------------------------------------------------------------------------------- names
def check_id(name, what="seg_model ID"):
    """A seg_model ID (version name, model folder) or unique_region must not contain '__' (the name separator)."""
    name = str(name)
    if not name.strip() or SEP in name or "/" in name or os.sep in name:
        raise SegStateError(f"{what} {name!r}: must be non-empty and contain no '{SEP}' and no '/' "
                            f"('{SEP}' separates region and seg_model in the file names).")
    return name


def set_name(key, seg_model):
    return f"{key}{SEP}{seg_model}"


def _paths(seg_dir, pickle_dir, stem):
    seg_dir, pickle_dir = str(seg_dir), str(pickle_dir)
    return {
        "features": os.path.join(seg_dir, f"{stem}_features.csv"),
        "masks": os.path.join(pickle_dir, f"masks_{stem}.npz"),
        "overlay": os.path.join(pickle_dir, f"overlay_{stem}.npz"),
        "seg_output": os.path.join(pickle_dir, f"seg_output_{stem}.pickle"),
        "overlay_pickle": os.path.join(pickle_dir, f"overlay_{stem}.pickle"),
        "mask_overview": os.path.join(seg_dir, MASK_SUBDIR, f"{stem}_mask_overview.png"),
        "mask_detail": os.path.join(seg_dir, MASK_SUBDIR, f"{stem}_mask_detail.png"),
    }


def set_files(seg_dir, pickle_dir, key, seg_model):
    """{kind: path} of the region's set for one seg_model (new names)."""
    return _paths(seg_dir, pickle_dir, set_name(key, seg_model))


def legacy_files(seg_dir, pickle_dir, key):
    """{kind: path} of the old names (before 2026-12-02: no seg_model in the name)."""
    return _paths(seg_dir, pickle_dir, key)


_NAME_RX = [
    ("features", re.compile(r"^(?P<stem>.+)_features\.csv$")),
    ("masks", re.compile(r"^masks_(?P<stem>.+)\.npz$")),
    ("overlay", re.compile(r"^overlay_(?P<stem>.+)\.npz$")),
    ("seg_output", re.compile(r"^seg_output_(?P<stem>.+)\.pickle$")),
    ("overlay_pickle", re.compile(r"^overlay_(?P<stem>.+)\.pickle$")),
    ("mask_overview", re.compile(r"^(?P<stem>.+)_mask_overview\.png$")),
    ("mask_detail", re.compile(r"^(?P<stem>.+)_mask_detail\.png$")),
]
REGION_KEY = re.compile(r"^(?P<slide>.+?)_reg(?P<num>\d+)$")


def parse_name(basename):
    """(kind, unique_region, seg_model or None) of a segmentation file name; None if it is not one.
    seg_model None = an old name. Only <slide>_regNNN regions count (not 'check_features.csv' etc.)."""
    for kind, rx in _NAME_RX:
        m = rx.match(basename)
        if not m:
            continue
        stem = m.group("stem")
        key, _, model = stem.partition(SEP)
        if not REGION_KEY.match(key):
            return None
        return kind, key, (model or None)
    return None


def region_key(name):
    """unique_region of a crop (.tif), a region name or a segmentation file name."""
    base = os.path.basename(str(name))
    p = parse_name(base)
    if p:
        return p[1]
    stem = base[:-4] if base.lower().endswith(".tif") else base
    return stem.split("_X")[0]               # = output_key of the batch function


def record_path(seg_dir, key):
    return os.path.join(str(seg_dir), RUNNER_DIR, f"{key}.done.json")


def failed_path(seg_dir, key):
    return os.path.join(str(seg_dir), RUNNER_DIR, f"{key}.failed.json")


def staging_dirs(seg_dir, key, seg_model):
    """(staging segmentation folder, staging pickle folder) for one attempt (same file system as the results)."""
    root = os.path.join(str(seg_dir), RUNNER_DIR, STAGING_DIR, f"{set_name(key, seg_model)}.{os.getpid()}")
    return root, os.path.join(root, "pickles")


def read_record(seg_dir, key):
    p = record_path(seg_dir, key)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def is_v2(rec):
    return bool(rec) and rec.get("record_version") == RECORD_VERSION


# ------------------------------------------------------------------------------------------- inventory
class Inventory:
    """The segmentation files of a folder, listed once: {key: {seg_model or None: {kind: path}}}."""

    def __init__(self, seg_dir, pickle_dir):
        self.seg_dir, self.pickle_dir = str(seg_dir), str(pickle_dir)
        self.sets = {}
        for folder in (self.seg_dir, self.pickle_dir, os.path.join(self.seg_dir, MASK_SUBDIR)):
            if not os.path.isdir(folder):
                continue
            for name in os.listdir(folder):
                p = parse_name(name)
                if not p:
                    continue
                kind, key, model = p
                want = os.path.dirname(_paths(self.seg_dir, self.pickle_dir, "x")[kind])
                if os.path.normpath(want) != os.path.normpath(folder):
                    continue                       # e.g. a features.csv in the pickle folder
                self.sets.setdefault(key, {}).setdefault(model, {})[kind] = os.path.join(folder, name)
        self.records = {}
        rdir = os.path.join(self.seg_dir, RUNNER_DIR)
        if os.path.isdir(rdir):
            for name in os.listdir(rdir):
                if name.endswith(".done.json"):
                    try:
                        with open(os.path.join(rdir, name)) as f:
                            self.records[name[: -len(".done.json")]] = json.load(f)
                    except (OSError, ValueError):
                        self.records[name[: -len(".done.json")]] = {"unreadable": True}
        self.failed = set()
        if os.path.isdir(rdir):
            self.failed = {n[: -len(".failed.json")] for n in os.listdir(rdir) if n.endswith(".failed.json")}

    def regions(self):
        return sorted(set(self.sets) | set(self.records) | self.failed)

    def mode(self):
        """records | legacy | mixed | empty (folder level)."""
        new = any(m is not None for s in self.sets.values() for m in s) or any(is_v2(r) for r in self.records.values())
        old = any(None in s and "features" in s[None] for s in self.sets.values())
        if new and old:
            return "mixed"
        return "records" if new else ("legacy" if old else "empty")


def complete(files):
    return all(k in files for k in REQUIRED)


def pickle_format(files):
    """A set (still) in the old pickle format: seg_output / overlay pickles, no masks npz."""
    return any(k in files for k in PICKLE_KINDS) and "masks" not in files


# ------------------------------------------------------------------------------------------- slim files
def save_masks(path, seg_output):
    """The label image(s) of a SPACEc seg_output (masks, and masks_nuclei / masks_cytoplasm if present), exact
    (dtype kept), compressed."""
    import numpy as np
    arrays = {k: np.squeeze(np.asarray(seg_output[k])) for k in ("masks", "masks_nuclei", "masks_cytoplasm")
              if seg_output.get(k) is not None}
    if "masks" not in arrays:
        raise SegStateError(f"no masks in the segmentation output ({sorted(seg_output)})")
    with open(path, "wb") as f:
        np.savez_compressed(f, **arrays)


def load_masks(path):
    """{masks, [masks_nuclei, masks_cytoplasm]} (2-D) from a masks_<...>.npz or an old seg_output_<...>.pickle."""
    import numpy as np
    if str(path).endswith(".npz"):
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    import pickle
    with open(path, "rb") as f:
        d = pickle.load(f)
    return {k: np.squeeze(np.asarray(d[k])) for k in ("masks", "masks_nuclei", "masks_cytoplasm")
            if d.get(k) is not None}


def save_overlay(path, overlay, scale=OVERLAY_SCALE):
    """The overlay of sp.pl.show_masks (float RGB 0..1, (1,) H x W x 3) as uint8 at 1/scale size: mean of each
    scale x scale block (thin mask outlines stay visible, fainter), compressed; the full size is stored too."""
    import numpy as np
    ov = np.squeeze(np.asarray(overlay))
    if ov.ndim not in (2, 3):
        raise SegStateError(f"overlay of shape {np.shape(overlay)}: expected H x W (x channels)")
    h, w = ov.shape[:2]
    hp, wp = -(-h // scale) * scale, -(-w // scale) * scale
    pad = [(0, hp - h), (0, wp - w)] + [(0, 0)] * (ov.ndim - 2)
    x = np.pad(ov.astype(np.float32), pad, mode="edge")
    x = x.reshape(hp // scale, scale, wp // scale, scale, *ov.shape[2:]).mean(axis=(1, 3))
    small = np.round(np.clip(x, 0, 1) * 255).astype(np.uint8)
    with open(path, "wb") as f:
        np.savez_compressed(f, overlay=small, full_shape=np.array([h, w]), scale=np.array(scale))


def load_overlay(path):
    """The overlay at full crop size (cell x/y line up): from overlay_<...>.npz (uint8, each pixel repeated) or
    an old overlay_<...>.pickle (as stored: float, maybe (1, H, W, 3))."""
    import numpy as np
    if str(path).endswith(".npz"):
        with np.load(path) as z:
            small, (h, w), s = z["overlay"], z["full_shape"], int(z["scale"])
        return np.repeat(np.repeat(small, s, axis=0), s, axis=1)[:h, :w]
    import pickle
    with open(path, "rb") as f:
        return pickle.load(f)


# ------------------------------------------------------------------------------------------- identity
def sha256_file(path, block=64 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(block)
            if not b:
                return h.hexdigest()
            h.update(b)


def _md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def _slide_of(key):
    m = REGION_KEY.match(key)
    if not m:
        raise SegStateError(f"not a region name (<slide>_regNNN): {key}")
    return m.group("slide")


class CropInfo:
    """Manifest and offsets per slide, read once (crop folder = tissue_extract_dir_01)."""

    def __init__(self, crop_dir):
        self.crop_dir = str(crop_dir)
        self._manifest, self._offsets = {}, {}

    def manifest(self, slide):
        if slide not in self._manifest:
            p = os.path.join(self.crop_dir, f"{slide}_handover.csv")
            rows = None
            if os.path.exists(p):
                import pandas as pd
                t = pd.read_csv(p, dtype={"file": str, "sha256": str})
                rows = {r.file: (int(r.bytes), str(r.sha256)) for r in t.itertuples(index=False)}
            self._manifest[slide] = (p, rows)
        return self._manifest[slide]

    def offsets(self, slide):
        if slide not in self._offsets:
            p = os.path.join(self.crop_dir, f"{slide}_region_offsets.csv")
            rows = None
            if os.path.exists(p):
                import pandas as pd
                t = pd.read_csv(p)
                col = "region" if "region" in t.columns else ("unique_region" if "unique_region" in t.columns else None)
                if col is None:
                    raise SegStateError(f"{p}: no 'region' column")
                rows = {str(r[col]): {k: int(r[k]) for k in ("x", "y", "w", "h") if k in t.columns}
                        for _, r in t.iterrows()}
            self._offsets[slide] = (p, rows)
        return self._offsets[slide]


def stale_reason(crops, tif):
    """"not in <slide>_handover.csv" if ``tif``'s slide has a manifest that does not list it, else None.
    ``crops``: a CropInfo (or the crop folder). A name that is not <slide>_regNNN.tif: None (as before)."""
    if not isinstance(crops, CropInfo):
        crops = CropInfo(crops)
    m = REGION_KEY.match(region_key(tif))
    if not m:
        return None
    path, rows = crops.manifest(m.group("slide"))
    if rows is None or os.path.basename(str(tif)) in rows:
        return None
    return f"not in {os.path.basename(path)}"


def split_stale(crops, tifs):
    """(live, stale): ``tifs`` without the stale crops, and a Status (state "stale", the reason) for each of those."""
    if not isinstance(crops, CropInfo):
        crops = CropInfo(crops)
    live, stale = [], []
    for t in tifs:
        why = stale_reason(crops, t)
        if why is None:
            live.append(t)
        else:
            stale.append(Status(region_key(t), "", STALE, [why]))
    return live, stale


def _shape(path):
    try:
        import tifffile
        with tifffile.TiffFile(path) as t:
            return [int(v) for v in t.series[0].shape]
    except Exception as e:                      # noqa: BLE001 - recorded, compared as text
        return f"unreadable: {type(e).__name__}"


def crop_identity(crop_dir, tif, info=None, compute=True, previous=None):
    """What identifies the crop: file, bytes, mtime_ns, shape, offset (+ offsets file), checksum + its source.

    checksum: the handover manifest's sha256 (source "manifest"; stops if the manifest's size differs from the
    file), else the computed sha256 (source "computed"): reused from ``previous`` (an earlier identity) when bytes
    and mtime_ns are unchanged, computed when ``compute``, else None (source "not computed": counts as changed).
    """
    info = info or CropInfo(crop_dir)
    path = os.path.join(str(crop_dir), tif)
    if not os.path.exists(path):
        raise SegStateError(f"no crop {tif} in {crop_dir}")
    st = os.stat(path)
    key = region_key(tif)
    slide = _slide_of(key)
    prev = previous or {}
    same_file = prev.get("bytes") == int(st.st_size) and prev.get("mtime_ns") == int(st.st_mtime_ns)
    # the image shape: read from the TIFF only for a new or changed crop (reading it walks every page header:
    # minutes for 438 multi-GB crops on cephfs-2); unchanged size + mtime = the recorded shape, like the checksum
    shape = prev["shape"] if same_file and isinstance(prev.get("shape"), list) else _shape(path)
    out = {"file": tif, "bytes": int(st.st_size), "mtime_ns": int(st.st_mtime_ns), "shape": shape}
    off_file, off_rows = info.offsets(slide)
    out["offsets_file"] = os.path.basename(off_file) if off_rows is not None else None
    out["offset"] = (off_rows or {}).get(key) if off_rows is not None else None
    man_file, man_rows = info.manifest(slide)
    if man_rows is not None and tif in man_rows:
        size, sha = man_rows[tif]
        if size != out["bytes"]:
            raise SegStateError(f"{tif}: {out['bytes']} bytes, its handover manifest {os.path.basename(man_file)} "
                                f"says {size}: the crop was changed after the handover.")
        out.update(checksum=sha, checksum_source="manifest", checksum_seconds=0.0)
        return out
    if prev.get("checksum") and same_file:
        out.update(checksum=prev["checksum"], checksum_source=prev.get("checksum_source", "computed"),
                   checksum_seconds=prev.get("checksum_seconds"))
        return out
    if compute:
        t0 = time.time()
        out.update(checksum=sha256_file(path), checksum_source="computed",
                   checksum_seconds=round(time.time() - t0, 1))
    else:
        out.update(checksum=None, checksum_source="not computed", checksum_seconds=None)
    return out


def channelnames_identity(data_path, key):
    from phenalizer import channels
    p = channels.region_channels_file(str(data_path), key)
    return {"file": os.path.basename(p), "sha256": sha256_file(p)}


# ------------------------------------------------------------------------------------------- expected
class Context:
    """Folders + settings of one segmentation folder (the notebook's directories and settings)."""

    def __init__(self, settings, seg_dir, pickle_dir, crop_dir, data_path, root_path=None, mesmer_model_dir=None):
        self.settings = settings
        self.mesmer_model_dir = mesmer_model_dir       # config mesmer_model_dir; None = models/ in the working directory
        self.root_path = str(root_path) if root_path is not None else None
        self.seg_dir, self.pickle_dir = str(seg_dir), str(pickle_dir)
        self.crop_dir, self.data_path = str(crop_dir), str(data_path)
        self.crops = CropInfo(crop_dir)
        self._inv = None

    @classmethod
    def from_directories(cls, d, settings):
        return cls(settings, d.segmentation_dir_02, d.pickle_dir, d.tissue_extract_dir_01, d.data_path, d.root_path,
                   getattr(d, "mesmer_model_dir", None))

    @property
    def inventory(self):
        if self._inv is None:
            self._inv = Inventory(self.seg_dir, self.pickle_dir)
        return self._inv

    def refresh(self):
        self._inv = None
        return self

    @property
    def project(self):
        return self.settings.path.parent.name

    def recipe_for(self, seg_model):
        """The membrane recipe of a seg_model ID; a trained model stops (not supported yet)."""
        kind, name = self.settings.seg_model_source(seg_model)
        if kind != "version":
            raise SegStateError(f"seg_model {seg_model!r} is a trained model ({name}): not supported yet "
                                "(only segmentation versions of settings.yaml can be run).")
        return self.settings.membrane_recipe(name)

    def seg_params(self):
        seg = self.settings["segmentation"]
        return {"nuclei_channel": seg["nuclei_channel"], "diameter": seg["diameter"]}


def seg_models_for(ctx, keys):
    """{unique_region: seg_model}: from root_path/metadata.csv (validated, phenalizer.metadata.seg_models) when
    settings.yaml has a metadata section, else segmentation.active for every region. Every ID is checked ('__')."""
    for k in keys:
        check_id(k, "unique_region")
    if ctx.settings.metadata_spec():
        from phenalizer import metadata
        if ctx.root_path is None:
            raise SegStateError("settings.yaml has a metadata section: root_path (metadata.csv) is needed")
        by = metadata.seg_models(os.path.join(ctx.root_path, "metadata.csv"), ctx.settings, list(keys))
    else:
        active = ctx.settings.segmentation_version()
        by = {k: active for k in keys}
    for m in set(by.values()):
        check_id(m)
    return by


# ------------------------------------------------------------------------------------------- status
class Status:
    def __init__(self, key, seg_model, state, reasons=(), record=None, files=None, other_sets=()):
        self.key, self.seg_model, self.state = key, seg_model, state
        self.reasons = list(reasons)
        self.record = record
        self.files = files or {}
        self.other_sets = list(other_sets)

    @property
    def used(self):
        """The seg_model that made the region's current files ("" if none)."""
        r = self.record or {}
        return str(r.get("seg_model") or r.get("segmentation_version") or "")

    def line(self):
        why = f": {'; '.join(self.reasons)}" if self.reasons else ""
        return f"{self.key}  seg_model {self.seg_model}  {self.state}{why}"

    def __repr__(self):
        return f"Status({self.line()})"


def _compare(rec, want):
    """Reasons why the record no longer matches (empty = up to date)."""
    why = []
    if rec.get("seg_model") != want["seg_model"]:
        why.append(f"seg_model {rec.get('seg_model')!r} -> {want['seg_model']!r}")
    if rec.get("membrane_recipe") != want["membrane_recipe"]:
        why.append(f"recipe {rec.get('membrane_recipe')} -> {want['membrane_recipe']}")
    for k, v in want["params"].items():
        if (rec.get("params") or {}).get(k) != v:
            why.append(f"{k} {(rec.get('params') or {}).get(k)!r} -> {v!r}")
    rc, wc = rec.get("crop") or {}, want["crop"]
    for k in ("file", "bytes", "shape", "offset"):
        if rc.get(k) != wc.get(k):
            why.append(f"crop {k} {rc.get(k)!r} -> {wc.get(k)!r}")
    if wc.get("checksum") is None:
        why.append("crop changed (size or date) and was not re-hashed")
    elif rc.get("checksum") != wc.get("checksum"):
        why.append(f"crop sha256 {str(rc.get('checksum'))[:12]} -> {str(wc.get('checksum'))[:12]} "
                   f"({wc.get('checksum_source')})")
    if (rec.get("channelnames") or {}).get("sha256") != want["channelnames"]["sha256"]:
        why.append(f"channel file {want['channelnames']['file']} changed")
    return why


def expected(ctx, tif, seg_model, previous_crop=None, compute=True):
    """What a region's record must hold to be up to date."""
    key = region_key(tif)
    return {
        "seg_model": seg_model,
        "membrane_recipe": ctx.recipe_for(seg_model)["fingerprint"],
        "params": ctx.seg_params(),
        "crop": crop_identity(ctx.crop_dir, tif, ctx.crops, compute=compute, previous=previous_crop),
        "channelnames": channelnames_identity(ctx.data_path, key),
    }


def region_status(ctx, tif, seg_model, rehash=True):
    """The state of one region against its seg_model: up_to_date | todo | out_of_date | failed | partial |
    doubled | legacy | stale, with the reasons. ``rehash``: re-hash a crop without manifest whose size/date changed."""
    key = region_key(tif)
    why_stale = stale_reason(ctx.crops, tif)
    if why_stale:
        return Status(key, seg_model, STALE, [why_stale])
    inv = ctx.inventory
    sets = inv.sets.get(key, {})
    rec = inv.records.get(key)
    v2 = is_v2(rec)
    legacy = sets.get(None, {})
    new_sets = {m: f for m, f in sets.items() if m is not None}
    full = sorted(m for m, f in new_sets.items() if complete(f))
    if legacy and (new_sets or v2):
        return Status(key, seg_model, DOUBLED, [f"old-style files {sorted(legacy)} next to the new names "
                                                f"{sorted(new_sets)}"], rec, other_sets=["<old names>"] + sorted(new_sets))
    if len(full) > 1:
        return Status(key, seg_model, DOUBLED, [f"complete sets of {full}"], rec, other_sets=full)
    if legacy:
        st = LEGACY if complete(legacy) or "features" in legacy else PARTIAL
        return Status(key, seg_model, st, ["old names, no record"] if st == LEGACY else
                      [f"old names, incomplete: {sorted(legacy)}"], rec, files=legacy)
    if key in inv.failed:
        try:
            with open(failed_path(ctx.seg_dir, key)) as f:
                err = json.load(f).get("error", "")
        except (OSError, ValueError):
            err = "?"
        return Status(key, seg_model, FAILED, [f"last attempt failed: {err}"], rec, other_sets=sorted(new_sets))
    if not v2:
        if new_sets:
            return Status(key, seg_model, PARTIAL, [f"files of {sorted(new_sets)} without a record"], rec,
                          other_sets=sorted(new_sets))
        return Status(key, seg_model, TODO, [], rec)
    used = rec.get("seg_model")
    files = new_sets.get(used, {})
    if pickle_format(files):
        return Status(key, seg_model, OUT_OF_DATE, ["old file format (seg_output/overlay pickles; now masks_/overlay_"
                                                    "*.npz): re-segment"], rec, files, other_sets=sorted(new_sets))
    if not complete(files):
        missing = [k for k in REQUIRED if k not in files]
        return Status(key, seg_model, PARTIAL, [f"record says {used}, missing {missing}"], rec, files,
                      other_sets=sorted(new_sets))
    others = sorted(m for m in new_sets if m != used)
    if others:
        return Status(key, seg_model, PARTIAL, [f"leftover files of {others}"], rec, files, other_sets=others)
    try:
        want = expected(ctx, tif, seg_model, previous_crop=rec.get("crop"), compute=rehash)
    except Exception as e:                       # noqa: BLE001 - e.g. a trained model, a changed manifest
        return Status(key, seg_model, OUT_OF_DATE, [f"cannot check: {e}"], rec, files)
    why = _compare(rec, want)
    return Status(key, seg_model, OUT_OF_DATE if why else UP_TO_DATE, why, rec, files)


def statuses(ctx, tifs, seg_models, rehash=True, progress=None):
    """[Status] for every crop (seg_models: {unique_region: seg_model}). ``progress``: print a line every that
    many regions (long lists on a slow file system), else nothing."""
    import sys
    ctx.refresh()
    out, t0 = [], time.time()
    for i, t in enumerate(tifs, 1):
        out.append(region_status(ctx, t, seg_models[region_key(t)], rehash=rehash))
        if progress and (i % progress == 0 or i == len(tifs)):
            print(f"  checked {i} of {len(tifs)} regions ({time.time() - t0:.0f} s)", file=sys.stderr, flush=True)
    return out


def zero_cell(rec):
    """A version-2 record of a region where Mesmer found no cells (a valid result: an empty punch, a fragment)."""
    return is_v2(rec) and rec.get("cells") == 0


def summary(sts):
    n = {}
    for s in sts:
        n[s.state] = n.get(s.state, 0) + 1
    return ", ".join(f"{k} {v}" for k, v in sorted(n.items()))


# ------------------------------------------------------------------------------------------- selection
def select_crops(crop_dir, settings, slides=None, regions=None):
    """(picked, ignored): the crops (.tif) of the slides in settings.yaml (all .tif if none are listed), optionally
    only some slide tags (e.g. TMA2) or unique_regions. A unique_region with '__' stops."""
    from phenalizer import channels
    known = {channels.slide_stem(s) for s in settings["tissue_extraction"]["slides"]}
    crops = sorted(f for f in os.listdir(str(crop_dir)) if f.lower().endswith(".tif"))
    rx = re.compile(r"^(?P<slide>.+?)_reg\d+\.tif$")
    picked, ignored = [], []
    for f in crops:
        m = rx.match(f)
        slide = m.group("slide") if m else None
        if not m or (known and slide not in known):
            ignored.append(f)
            continue
        if slides and not any(re.search(rf"(^|_){re.escape(t)}(_|$)", slide) for t in slides):
            continue
        if regions and region_key(f) not in regions:
            continue
        check_id(region_key(f), "unique_region")
        picked.append(f)
    if regions:
        lost = sorted(set(regions) - {region_key(f) for f in picked})
        if lost:
            raise SegStateError(f"no crop for {lost} in {crop_dir}")
    return picked, ignored


# ------------------------------------------------------------------------------------------- writing
def _host_info():
    import platform
    import socket
    cpu = ""
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.lower().startswith("model name"):
                    cpu = line.split(":", 1)[1].strip()
                    break
    except OSError:
        cpu = platform.processor()
    try:
        affinity = len(os.sched_getaffinity(0))
    except AttributeError:
        affinity = os.cpu_count()
    threads = {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS",
                                              "SLURM_CPUS_PER_TASK")}
    threads["cpus_available"] = affinity
    try:
        import sys
        if "tensorflow" in sys.modules:
            tf = sys.modules["tensorflow"]
            threads["tf_intra_op"] = tf.config.threading.get_intra_op_parallelism_threads()
            threads["tf_inter_op"] = tf.config.threading.get_inter_op_parallelism_threads()
    except Exception:                           # noqa: BLE001
        pass
    from importlib import metadata as im
    pk = {}
    for p in ("spacec", "deepcell", "tensorflow", "numpy"):
        try:
            pk[p] = im.version(p)
        except im.PackageNotFoundError:
            pk[p] = None
    pk["python"] = platform.python_version()
    return {"host": socket.gethostname(), "cpu_model": cpu, "threads": threads, "packages": pk,
            "slurm_job": os.environ.get("SLURM_JOB_ID"), "slurm_array_job": os.environ.get("SLURM_ARRAY_JOB_ID"),
            "slurm_task": os.environ.get("SLURM_ARRAY_TASK_ID")}


def thread_count(rec):
    """The thread count a record reports: TF intra-op if known (0 = TF default = all CPUs), else OMP/cpus."""
    t = (rec or {}).get("threads") or {}
    for k in ("tf_intra_op", "OMP_NUM_THREADS"):
        if t.get(k) not in (None, "", 0):
            return str(t[k])
    return f"default ({t.get('cpus_available')} cpus)"


def _move(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    try:
        os.replace(src, dst)
    except OSError:                              # other file system: copy, then remove
        shutil.move(src, dst)


def _remove_set(files):
    for p in files.values():
        if os.path.exists(p):
            os.remove(p)


def write_failure(ctx, key, seg_model, error):
    p = failed_path(ctx.seg_dir, key)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as fh:
        json.dump({"unique_region": key, "seg_model": seg_model, "error": str(error)[:2000],
                   "time": time.strftime("%Y-%m-%d %H:%M:%S"), **_host_info()}, fh, indent=1)


def run_region(ctx, tif, seg_model, segment_fn, runner, force=False, extra=None):
    """Segment one region if it is not up to date, with the temp -> rename -> delete-old protocol.

    ``segment_fn(tif, seg_dir, pickle_dir, name_suffix, recipe)`` writes the set into the given (staging) folders
    (the batch function with name_suffix='__<seg_model>'). Returns (result, Status before): "skipped" (up to date),
    "stale" (not in its slide's manifest: never segmented) or "done". Stops on doubled / legacy / mixed folders; a
    failure writes <key>.failed.json and re-raises.
    """
    key = check_id(region_key(tif), "unique_region")
    check_id(seg_model)
    ctx.refresh()
    if ctx.inventory.mode() in ("legacy", "mixed"):
        raise SegStateError(f"{ctx.seg_dir} holds old-style results (no seg_model in the file names): segment into "
                            "a new folder (root_path / scratch_path); old folders are only read (legacy mode).")
    before = region_status(ctx, tif, seg_model)
    if before.state == STALE:
        return "stale", before                             # never segmented, not even with force
    if before.state == UP_TO_DATE and not force:
        return "skipped", before
    if before.state in (DOUBLED, LEGACY):
        raise SegStateError(f"{before.line()}: decide which set to keep and delete the other one by hand.")
    recipe = ctx.recipe_for(seg_model)                     # stops for a trained model
    t0 = time.time()
    prev_crop = (before.record or {}).get("crop") if is_v2(before.record) else None
    crop = crop_identity(ctx.crop_dir, tif, ctx.crops, compute=True, previous=prev_crop)
    names = channelnames_identity(ctx.data_path, key)
    sdir, pdir = staging_dirs(ctx.seg_dir, key, seg_model)
    if os.path.exists(sdir):
        shutil.rmtree(sdir)
    os.makedirs(pdir)
    suffix = SEP + seg_model
    try:
        segment_fn(tif, sdir, pdir, suffix, recipe)
        staged = {k: p for k, p in set_files(sdir, pdir, key, seg_model).items() if os.path.exists(p)}
        missing = [k for k in REQUIRED if k not in staged]
        if missing:
            raise SegStateError(f"{key}: the segmentation wrote no {missing} (see the SPACEc messages above)")
        n_cells = None
        if os.path.getsize(staged["features"]) < 10:
            # SPACEc writes an empty table both when Mesmer finds no cells and when feature extraction fails:
            # only an all-zero mask makes it a valid result (0 cells: an empty punch / fragment; status and 03.1
            # name it, metadata region_type excluded removes it later)
            if "masks" in staged and not load_masks(staged["masks"])["masks"].any():
                n_cells = 0
            else:
                raise SegStateError(f"{key}: empty feature table (SPACEc only prints a feature-extraction error)")
        now = os.stat(os.path.join(ctx.crop_dir, tif))
        if (now.st_size, now.st_mtime_ns) != (crop["bytes"], crop["mtime_ns"]):
            raise SegStateError(f"{tif} changed during the segmentation")
        import pandas as pd
        if n_cells is None:
            n_cells = len(pd.read_csv(staged["features"], usecols=[0]))
    except BaseException as e:
        write_failure(ctx, key, seg_model, f"{type(e).__name__}: {e}")
        shutil.rmtree(sdir, ignore_errors=True)
        raise
    # complete: rename into place, write the record, delete every other set of the region
    final = set_files(ctx.seg_dir, ctx.pickle_dir, key, seg_model)
    for k, p in staged.items():
        _move(p, final[k])
    for k in KINDS:                                         # e.g. an old mask_detail of the same seg_model
        if k not in staged and os.path.exists(final[k]):
            os.remove(final[k])
    import resource
    rec = {
        "record_version": RECORD_VERSION, "unique_region": key, "region": key, "tif": tif,
        "seg_model": seg_model, "seg_model_source": "version",
        "segmentation_version": recipe["version"],          # read by older readers (metadata.segmentation_used)
        "membrane_recipe": recipe["fingerprint"],
        "recipe": {"membrane": {c: list(v) for c, v in recipe["membrane"].items()},
                   "global_threshold": list(recipe["global_threshold"])},
        "params": ctx.seg_params(), "crop": crop, "channelnames": names,
        "files": {k: os.path.relpath(final[k], ctx.seg_dir) for k in staged},
        "cells": n_cells, "seconds": round(time.time() - t0, 1),
        "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2),
        "runner": runner, "settings": str(ctx.settings.path),
        "settings_md5": _md5(ctx.settings.path),
        **_host_info(), "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    rec.update(extra or {})
    rp = record_path(ctx.seg_dir, key)
    os.makedirs(os.path.dirname(rp), exist_ok=True)
    with open(rp + ".part", "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(rp + ".part", rp)
    if os.path.exists(failed_path(ctx.seg_dir, key)):
        os.remove(failed_path(ctx.seg_dir, key))
    ctx.refresh()
    for m, files in ctx.inventory.sets.get(key, {}).items():
        if m != seg_model:
            _remove_set(files)
    shutil.rmtree(sdir, ignore_errors=True)
    ctx.refresh()
    return "done", before


# ------------------------------------------------------------------------------------------- folder records
def write_version_records(ctx, versions, stamp_settings=True):
    """segmentation_<version>.yaml (+ settings copy) for every version used in the folder."""
    out = []
    for v in sorted(set(versions)):
        out.append(str(ctx.settings.save_segmentation_record(ctx.seg_dir, v)))
        if stamp_settings:
            out.append(str(ctx.settings.save_copy(ctx.seg_dir, f"settings_used_02_segmentation_{v}.yaml")))
    return out


# ------------------------------------------------------------------------------------------- readers
def find_set(seg_dir, pickle_dir, key, inv=None):
    """{kind: path} + seg_model of the one set of a region for readers (compare_runs, pdo, check_feature_pages):
    the record's set, else the only set (old or new names). Stops when there are two. The masks are under "masks"
    (npz) or "seg_output" (old pickle): ``masks_file(files)``; both open with ``load_masks``."""
    inv = inv or Inventory(seg_dir, pickle_dir)
    sets = inv.sets.get(key, {})
    rec = inv.records.get(key)
    if is_v2(rec) and rec.get("seg_model") in sets:
        return rec["seg_model"], sets[rec["seg_model"]]
    if len(sets) == 1:
        (m, f), = sets.items()
        return m, f
    if not sets:
        raise SegStateError(f"no segmentation files of {key} in {seg_dir}")
    raise SegStateError(f"{key}: several sets in {seg_dir}: {sorted(str(m) for m in sets)}")


def masks_file(files):
    """The file with a set's masks: masks npz, else the old seg_output pickle (None if neither)."""
    return files.get("masks") or files.get("seg_output")


def features_path(seg_dir, key):
    """The feature table of a region for readers that only know segmentation_dir_02 (asinh layer, PDO lumen):
    the record's seg_model, else the only table of the region (new or old name). Stops when there are several."""
    seg_dir = str(seg_dir)
    rec = read_record(seg_dir, key)
    if is_v2(rec):
        p = set_files(seg_dir, seg_dir, key, rec["seg_model"])["features"]
        if os.path.exists(p):
            return p
    found = [p for p in glob.glob(os.path.join(glob.escape(seg_dir), f"{glob.escape(key)}*_features.csv"))
             if (parse_name(os.path.basename(p)) or (None, None))[1] == key]
    if len(found) == 1:
        return found[0]
    if not found:
        raise FileNotFoundError(f"no feature table for region {key!r} in {seg_dir}")
    raise SegStateError(f"{key}: several feature tables in {seg_dir}: {sorted(os.path.basename(p) for p in found)}")


def region_sets(seg_dir, pickle_dir):
    """{unique_region: {kind: path}} of every region of a folder (one set each; see find_set)."""
    inv = Inventory(seg_dir, pickle_dir)
    return {k: find_set(seg_dir, pickle_dir, k, inv)[1] for k in sorted(inv.sets)}


def files_for_03(ctx, warn=print):
    """03.1's check before reading the segmentation: {unique_region: {features, overlay, seg_model_used}}.

    New-style folder: every crop of the settings' slides must be up to date against its seg_model (the same
    check as the segmenter); anything missing, out of date, failed, partial or doubled stops with the list.
    Legacy folder (old names, no record, no metadata section): the old files, read as before, with a warning.
    """
    inv = ctx.refresh().inventory
    mode = inv.mode()
    if mode == "mixed":
        bad = [k for k, s in inv.sets.items() if None in s and len(s) > 1]
        raise SegStateError(f"{ctx.seg_dir}: old-style and new-style files mixed (e.g. {bad[:5]}); stop.")
    if mode == "legacy":
        if ctx.settings.metadata_spec():
            raise SegStateError(f"{ctx.seg_dir}: old-style results (no seg_model in the names, no records), but "
                                f"settings.yaml has a metadata section: re-segment with the current code.")
        warn(f"WARNING legacy mode (project {ctx.project}): {ctx.seg_dir} has old file names and no version-2 segmentation "
             "records, so nothing is checked (seg_model, crop, recipe, channel file); read as before.")
        out = {}
        for k in sorted(inv.sets):
            f = inv.sets[k].get(None, {})
            if "features" in f:
                out[k] = {"features": f["features"], "overlay": f.get("overlay") or f.get("overlay_pickle"),
                          "seg_model_used": None}
        return out
    tifs, _ = select_crops(ctx.crop_dir, ctx.settings)
    tifs, stale = split_stale(ctx.crops, tifs)
    if stale:
        warn(f"WARNING {len(stale)} stale crop(s), not read: " + "; ".join(s.line() for s in stale))
    if not tifs:
        raise SegStateError(f"no crops in {ctx.crop_dir}: the check needs them (crop identity)")
    sts = statuses(ctx, tifs, seg_models_for(ctx, [region_key(t) for t in tifs]))
    bad = [s for s in sts if s.state != UP_TO_DATE]
    if bad:
        raise SegStateError(f"segmentation not complete / not up to date ({summary(sts)}); re-segment these first "
                            "(02.1 / 02.2 / tools/segment_regions.py run only these):\n  "
                            + "\n  ".join(s.line() for s in bad))
    empty = [s.key for s in sts if zero_cell(s.record)]
    if empty:
        warn(f"WARNING {len(empty)} region(s) where Mesmer found no cells, not read (an empty punch or fragment: "
             f"set region_type excluded in metadata.csv, or leave it out of the extraction): {empty}")
    extra = sorted(set(inv.sets) - {region_key(t) for t in tifs})
    if extra:
        warn(f"WARNING {len(extra)} region(s) with segmentation files but no crop of a slide in settings.yaml, "
             f"not read: {extra[:10]}")
    print(f"segmentation check: {len(sts)} regions up to date ({summary(sts)})")
    return {s.key: {"features": s.files["features"], "overlay": s.files.get("overlay"), "seg_model_used": s.used}
            for s in sts if not zero_cell(s.record)}
