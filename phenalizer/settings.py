"""Project settings, read from the ``settings.yaml`` of the project you are working in.

``settings.yaml`` is the one file that describes a project: which channels find the
tissue, the cut-offs per slide, the membrane marker set, filters, clustering settings and
the cluster annotation. Machine paths are NOT in it; they stay in ``config.hpc.yaml`` /
``config.wsl.yaml`` (see ``phenalizer/directories.py``).

Which file is used (first match wins):

1. the file named in the environment variable PHENALIZER_SETTINGS
2. ``settings.yaml`` in the current working directory (the project folder)

Use in a notebook::

    from phenalizer.settings import settings
    settings["tissue_extraction"]["channels"]
    settings.reload()          # after editing settings.yaml, no kernel restart needed

Values that are not given in ``settings.yaml`` fall back to DEFAULTS below. A misspelled
key is an error, so a typo cannot silently fall back to a default.
"""
import copy
import os
import re
from datetime import datetime
from pathlib import Path

import yaml

DEFAULTS = {
    "project": {
        "sample_type": "",
        "run_tag": "",
    },
    "tissue_extraction": {
        "channels": None,
        "sigma": 5,
        "histogram_bins": 150,
        "histogram_clip_percentile": 60,
        "padding": 0,
        "region_col": "region1",
        "slides": {},
        # Extractor v2 (phenalizer/extract.py); the defaults are the old behaviour.
        "reader": "page",                # page: decode whole pages; tiles: only the tiles of each region,
                                         #   an unreadable tile is filled with 0 and logged (not the page)
        "numbering": "y_then_x",         # y_then_x: old order; rows: left to right, top to bottom
        "row_gap": 0.5,                  # rows: new row where centroid y jumps > row_gap x median height
        "region_map": False,             # write <slide>_region_map.png and <slide>_region_offsets.csv
        "region_preview": False,         # after detection: <slide>_region_preview.png/.csv (boxes at padding)
        "merge_overlapping": False,      # merge regions whose crop boxes overlap (off: pieces stay apart)
        "metadata_csv": False,           # end of 01: create/extend <root_path>/metadata.csv from the region offsets
        "normalise": "minmax",           # tissue-find image: minmax (old) or glass (relative to the glass; pixels
                                         #   that are exactly 0 = not recorded are ignored)
    },
    # asinh transform of raw intensities: arcsinh(raw / cf). Used by SPACEc's ArcSin in 03.1
    # (adata.X before z-scoring), the DAPI plots in 03.1/04 and asinh_layer_from_features.
    "asinh": {
        "cf": 150,                       # cofactor
    },
    "segmentation": {
        "nuclei_channel": "DAPI",
        "diameter": None,          # average cell diameter in pixels; None = estimated by the model
        "preview_region": None,    # region TIFF used to try out membrane settings; None = first region
        "active": None,
        "versions": {},
        # SLURM resources of tools/hpc/segment.sbatch (tools/segment_regions.py submit); None = the sbatch defaults.
        # Keys: partition, constraint, threads (= --cpus-per-task and the Mesmer/TensorFlow threads), mem, time.
        "slurm": None,
    },
    "preprocessing": {
        "area_filter_percentile": 1,     # drop cells below this percentile of area
        "dapi_filter_percentile": 1,     # drop cells below this percentile of DAPI; 0 keeps anucleated profiles
        "noise_quantile": 0.995,         # per region: drop cells above this quantile of the summed z-score
        "bright_cells": "remove",        # remove: drop those cells; flag: keep all, obs["bright_flag"] 1 = above, 0 = not
        "subsample": 2000000,            # cells kept for clustering if there are more
        "subsample_seed": 42,            # seed for that subsample; separate from clustering.seed on purpose
        "non_functional_markers": [],    # antibodies that did not work; left out of clustering
        "qc2_markers": [],               # markers for the QC2 plots in 03.1 (spaces or dots); [] = QC2 skipped
    },
    "clustering": {
        "algorithm": "flowSOM",          # flowSOM, leiden or louvain (sp.tl.clustering)
        "resolution": 1.5,               # leiden/louvain resolution; also part of the column name
        "som_grid": [15, 15],            # flowSOM grid (x, y)
        "n_neighbors": 10,               # neighbours for the kNN graph / UMAP
        "seed": 1234,
        "exclude_markers": ["DAPI"],     # markers not used for clustering
        "n_meta": 10,                    # number of consensus metaclusters
        "consensus_n_boot": 200,         # bootstrap runs for the consensus matrix
        "consensus_sample_frac": 0.9,    # fraction of cells per bootstrap run
        "consensus_seed": 42,
        "consensus_distance": "correlation",
        "consensus_linkage": "average",
        "umap_color": ["region"],        # obs columns to colour the UMAP by
        "subset": {},                    # cluster only these cells, e.g. {tissue_type: [PDO]}; {} = all
        "exclude": {},                   # then leave out these cells, e.g. {unique_region: [a, b]}; {} = none
        # How adata.X is made for clustering, from the cells left after subset and exclude.
        #   method legacy: X from 03.1 as it is (per-region z-score, taken before the bright cells
        #                  were removed); zscore: z-score of layers["asinh"]; none: layers["asinh"] as it is
        #   scope (zscore only): all = over all clustered cells, unique_region = per region,
        #                  or any other obs column = per value of that column
        "normalisation": {"method": "legacy", "scope": "all"},
        "run_label": "",                 # added to the 04 output file names; "" = the names without it
    },
    # Organoid (PDO) finding (phenalizer/pdo.py). Optional: leave the section out and
    # nothing is run; see Settings.has_section("pdo").
    "pdo": {
        "method": "watershed",           # watershed (signal image) or graph (neighbour distance)
        "markers": [],                   # markers for the signal image; [] = plain cell density
        "lower_cutoff_percentile": 20,   # watershed: pixels below this percentile are background
        "upper_cutoff_percentile": 60,   # watershed: pixels above this percentile are organoid cores
        "sigma": 9,                      # watershed: Gaussian smoothing of the signal image (pixels)
        "min_cells": 20,                 # organoids with fewer cells are dropped (cells unassigned)
        "neighbour_distance": 30,        # graph: cells closer than this (pixels) are connected
        "split_by_lumen": False,         # watershed: split touching organoids at their lumens
        "min_lumen_px": 300,             # watershed: smallest hole (pixels) counted as a lumen
        "close_px": None,                # watershed: close gaps in the organoid mask (disk radius, px); None = off
        "solid_regions": [],             # unique_region names of solid tissue: marked (obs PDO_solid), never split
        # Lumen readout (pdo.lumen_readout): mean intensity of secreted markers in each organoid's lumen,
        # from the region TIFFs and the Mesmer cell masks. Off while lumen_markers is [].
        "lumen_markers": [],             # markers read in the lumen, e.g. [Tn.antigen, STn.antigen, T.antigen]
        # Smallest lumen, as a fraction of the median cell area of that region (1.0 = one median cell).
        # Smaller holes are mostly gaps between neighbouring cells, not lumens.
        "lumen_min_cells": 1.0,
        "lumen_close_px": 6,             # closing (disk radius, px) that bridges gaps between an organoid's cells
        "lumen_cell_margin_px": 2,       # lumen pixels keep this distance from any cell mask
    },
    # Accepted but not checked yet; the annotation notebook comes later.
    "annotation": {},
    # QuPath annotation (tools/hpc/annotation_trial.sh prepare): the three folder lines at the top of
    # create_projects.groovy, filled into the copy in every download/ folder. Paths on the annotator's PC,
    # forward slashes; {tag} = the slide tag (slide1, TMA5, ...). Empty = the line stays empty in the script
    # (the annotator sets it there; an empty CLASSES_FILE takes the qupath_classes.csv in or below IMAGES_DIR).
    "qupath": {
        "images_dir": "",                # e.g. 'C:/ITCAIM_annotations/{tag}'
        "projects_dir": "",              # e.g. 'C:/ITCAIM_annotations/qupath'
        "classes_file": "",              # e.g. 'C:/ITCAIM_annotations/{tag}/qupath_classes.csv'
    },
    # The metadata.csv columns of the project (data dictionary), one entry per column; {} = no checks (as before).
    # Per column: description, read_by, required_before (segmentation_round2 | preprocessing | clustering),
    # allowed: [values] or free_text: true, example, new_rows (value notebook 01 writes into every row).
    # seg_model: no allowed list; allowed = the segmentation version names + the model folders in models/;
    # new_rows defaults to segmentation.active. See Settings.metadata_spec and phenalizer.metadata.validate.
    "metadata": {},
}
_UNCHECKED = {"annotation"}
_FREE_KEYS = {"metadata"}          # sections whose keys are names (columns), checked by _check_metadata
_METADATA_KEYS = {"description", "read_by", "required_before", "allowed", "free_text", "example", "new_rows"}
SEG_MODEL = "seg_model"
_PDO_METHODS = ("watershed", "graph")
_NORMALISATION_METHODS = ("legacy", "zscore", "none")
_BRIGHT_CELLS = ("remove", "flag")
_SLIDE_KEYS = {"lower_cutoff", "upper_cutoff", "regions", "note"}
_VERSION_KEYS = {"note", "global_threshold", "membrane"}
_SLURM_KEYS = {"partition", "constraint", "threads", "mem", "time"}
ID_SEP = "__"     # separates unique_region and seg_model in the segmentation file names: not allowed in an ID


class SettingsError(ValueError):
    """A problem in settings.yaml, with a message that says what to change."""


def _find_settings():
    env = os.environ.get("PHENALIZER_SETTINGS")
    if env:
        path = Path(env).expanduser()
        if not path.exists():
            raise FileNotFoundError(f"PHENALIZER_SETTINGS points to a missing file: {path}")
        return path
    path = Path.cwd() / "settings.yaml"
    if path.exists():
        return path
    raise FileNotFoundError(
        f"No settings.yaml found in {Path.cwd()}. Start the notebook from its project folder "
        "(projects/<name>/), or set the environment variable PHENALIZER_SETTINGS."
    )


def _check_and_merge(raw, path):
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        raise SettingsError(f"{path}: the file must contain sections such as 'tissue_extraction:'.")
    unknown = sorted(set(raw) - set(DEFAULTS))
    if unknown:
        raise SettingsError(f"{path}: unknown section(s) {unknown}. Known sections: {sorted(DEFAULTS)}")
    merged = copy.deepcopy(DEFAULTS)
    for section, values in raw.items():
        if values is None:
            continue
        if not isinstance(values, dict):
            raise SettingsError(f"{path}: section '{section}' must contain 'key: value' lines.")
        if section not in _UNCHECKED | _FREE_KEYS:
            bad = sorted(set(values) - set(DEFAULTS[section]))
            if bad:
                raise SettingsError(
                    f"{path}: unknown key(s) {bad} in section '{section}'. "
                    f"Known keys: {sorted(DEFAULTS[section])}"
                )
        merged[section].update(values)

    slides = merged["tissue_extraction"]["slides"] or {}
    for name, entry in slides.items():
        entry = entry or {}
        bad = sorted(set(entry) - _SLIDE_KEYS)
        if bad:
            raise SettingsError(f"{path}: slide '{name}' has unknown key(s) {bad}. Known: {sorted(_SLIDE_KEYS)}")
        slides[name] = entry
    merged["tissue_extraction"]["slides"] = slides

    te = merged["tissue_extraction"]
    if te["reader"] not in ("page", "tiles"):
        raise SettingsError(f"{path}: tissue_extraction 'reader: {te['reader']}' must be page or tiles.")
    if te["numbering"] not in ("y_then_x", "rows"):
        raise SettingsError(f"{path}: tissue_extraction 'numbering: {te['numbering']}' must be y_then_x or rows.")
    gap = te["row_gap"]
    if isinstance(gap, bool) or not isinstance(gap, (int, float)) or not 0 < gap < 2:
        raise SettingsError(f"{path}: tissue_extraction 'row_gap: {gap}' must be a number between 0 and 2 (e.g. 0.5).")
    if not isinstance(te["region_map"], bool):
        raise SettingsError(f"{path}: tissue_extraction 'region_map: {te['region_map']}' must be true or false.")
    if not isinstance(te["merge_overlapping"], bool):
        raise SettingsError(f"{path}: tissue_extraction 'merge_overlapping: {te['merge_overlapping']}' must be true or false.")
    if not isinstance(te["region_preview"], bool):
        raise SettingsError(f"{path}: tissue_extraction 'region_preview: {te['region_preview']}' must be true or false.")
    if not isinstance(te["metadata_csv"], bool):
        raise SettingsError(f"{path}: tissue_extraction 'metadata_csv: {te['metadata_csv']}' must be true or false.")
    if te["normalise"] not in ("minmax", "glass"):
        raise SettingsError(f"{path}: tissue_extraction 'normalise: {te['normalise']}' must be minmax or glass.")

    seg = merged["segmentation"]
    versions = seg["versions"] or {}
    for name, entry in versions.items():
        if ID_SEP in str(name) or "/" in str(name):
            raise SettingsError(f"{path}: segmentation version '{name}': no '{ID_SEP}' and no '/' in a version name "
                                f"('{ID_SEP}' separates region and seg_model in the segmentation file names).")
        entry = entry or {}
        bad = sorted(set(entry) - _VERSION_KEYS)
        if bad:
            raise SettingsError(
                f"{path}: segmentation version '{name}' has unknown key(s) {bad}. Known: {sorted(_VERSION_KEYS)}"
            )
        for channel, triple in (entry.get("membrane") or {}).items():
            if not isinstance(triple, (list, tuple)) or len(triple) != 3:
                raise SettingsError(
                    f"{path}: segmentation version '{name}', channel '{channel}': expected "
                    "[low percentile, high percentile, weight]."
                )
        versions[name] = entry
    seg["versions"] = versions
    slurm = seg["slurm"]
    if slurm is not None:
        if not isinstance(slurm, dict):
            raise SettingsError(f"{path}: segmentation 'slurm' must contain key: value lines {sorted(_SLURM_KEYS)}.")
        bad = sorted(set(slurm) - _SLURM_KEYS)
        if bad:
            raise SettingsError(f"{path}: unknown key(s) {bad} in segmentation 'slurm'. Known: {sorted(_SLURM_KEYS)}")
        t = slurm.get("threads")
        if t is not None and (isinstance(t, bool) or not isinstance(t, int) or t < 1):
            raise SettingsError(f"{path}: segmentation slurm 'threads: {t}' must be a whole number >= 1.")
        for k in ("partition", "constraint", "mem", "time"):
            if slurm.get(k) is not None and not re.fullmatch(r"[A-Za-z0-9_.:,&|\[\]*+-]+", str(slurm[k])):
                raise SettingsError(f"{path}: segmentation slurm '{k}: {slurm[k]}': only letters, digits and _.:,&|[]*+-")
        seg["slurm"] = {k: (str(v) if k != "threads" else v) for k, v in slurm.items() if v is not None}
    if versions and seg["active"] not in versions:
        raise SettingsError(
            f"{path}: segmentation 'active: {seg['active']}' is not one of the versions {list(versions)}."
        )

    cl = merged["clustering"]
    for key, example in (("subset", "{tissue_type: [PDO]}"), ("exclude", "{unique_region: [name, name]}")):
        spec = cl[key]
        if spec is None:
            spec = {}
        if not isinstance(spec, dict):
            raise SettingsError(
                f"{path}: clustering '{key}' must look like {{column: [value, value]}}, e.g. {example}."
            )
        cl[key] = {str(col): list(vals) if isinstance(vals, (list, tuple)) else [vals] for col, vals in spec.items()}

    norm = cl["normalisation"]
    if norm is None:
        norm = {}
    if not isinstance(norm, dict):
        raise SettingsError(f"{path}: clustering 'normalisation' must contain 'method:' and 'scope:' lines.")
    bad = sorted(set(norm) - set(DEFAULTS["clustering"]["normalisation"]))
    if bad:
        raise SettingsError(f"{path}: unknown key(s) {bad} in clustering 'normalisation'. Known keys: [method, scope]")
    norm = {**DEFAULTS["clustering"]["normalisation"], **norm}
    if norm["method"] not in _NORMALISATION_METHODS:
        raise SettingsError(
            f"{path}: clustering normalisation 'method: {norm['method']}' must be one of {list(_NORMALISATION_METHODS)}."
        )
    if not isinstance(norm["scope"], str) or not norm["scope"].strip():
        raise SettingsError(
            f"{path}: clustering normalisation 'scope: {norm['scope']}' must be all, unique_region or an obs column name."
        )
    norm["scope"] = norm["scope"].strip()
    cl["normalisation"] = norm

    label = cl["run_label"]
    label = "" if label is None else str(label).strip()
    if not re.fullmatch(r"[A-Za-z0-9_.-]*", label):
        raise SettingsError(
            f"{path}: clustering 'run_label: {label}' may only contain letters, digits, '_', '-' and '.' "
            "(it becomes part of file names)."
        )
    cl["run_label"] = label

    merged["metadata"] = _check_metadata(merged, path)

    pp = merged["preprocessing"]
    qc2 = [] if pp["qc2_markers"] is None else pp["qc2_markers"]
    if not isinstance(qc2, (list, tuple)) or not all(isinstance(m, str) for m in qc2):
        raise SettingsError(f"{path}: preprocessing 'qc2_markers' must be a list of marker names, "
                            "e.g. [CD45, Pan-Cytokeratin].")
    pp["qc2_markers"] = list(qc2)
    if pp["bright_cells"] not in _BRIGHT_CELLS:
        raise SettingsError(
            f"{path}: preprocessing 'bright_cells: {pp['bright_cells']}' must be one of {list(_BRIGHT_CELLS)}."
        )
    seed = pp["subsample_seed"]
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise SettingsError(f"{path}: preprocessing 'subsample_seed: {seed}' must be a whole number >= 0.")

    cf = merged["asinh"]["cf"]
    if isinstance(cf, bool) or not isinstance(cf, (int, float)) or not cf > 0:
        raise SettingsError(f"{path}: asinh 'cf: {cf}' must be a positive number (the cofactor, e.g. 150).")

    pdo = merged["pdo"]
    if pdo["method"] not in _PDO_METHODS:
        raise SettingsError(f"{path}: pdo 'method: {pdo['method']}' must be one of {list(_PDO_METHODS)}.")
    if pdo["markers"] is None:
        pdo["markers"] = []
    if not isinstance(pdo["markers"], (list, tuple)):
        raise SettingsError(f"{path}: pdo 'markers' must be a list of marker names (or []).")
    if not (0 <= pdo["lower_cutoff_percentile"] < pdo["upper_cutoff_percentile"] <= 100):
        raise SettingsError(f"{path}: pdo needs 0 <= lower_cutoff_percentile < upper_cutoff_percentile <= 100.")
    if pdo["solid_regions"] is None:
        pdo["solid_regions"] = []
    if not isinstance(pdo["solid_regions"], (list, tuple)):
        raise SettingsError(f"{path}: pdo 'solid_regions' must be a list of unique_region names (or []).")
    pdo["solid_regions"] = [str(r) for r in pdo["solid_regions"]]
    if not isinstance(pdo["split_by_lumen"], bool):
        raise SettingsError(f"{path}: pdo 'split_by_lumen' must be true or false.")
    for key in ("min_lumen_px", "close_px"):
        v = pdo[key]
        if v is None and key == "close_px":
            continue
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not v > 0:
            raise SettingsError(f"{path}: pdo '{key}: {v}' must be a positive number of pixels"
                                + (" (or null)." if key == "close_px" else "."))
    if pdo["lumen_markers"] is None:
        pdo["lumen_markers"] = []
    if not isinstance(pdo["lumen_markers"], (list, tuple)):
        raise SettingsError(f"{path}: pdo 'lumen_markers' must be a list of marker names (or []).")
    pdo["lumen_markers"] = [str(m) for m in pdo["lumen_markers"]]
    for key, allow_zero in (("lumen_min_cells", True), ("lumen_close_px", False), ("lumen_cell_margin_px", True)):
        v = pdo[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or v < 0 or (v == 0 and not allow_zero):
            raise SettingsError(f"{path}: pdo '{key}: {v}' must be a "
                                + ("non-negative" if allow_zero else "positive") + " number.")
    return merged


MODELS_DIR = "models"                    # projects/<name>/models/, next to settings.yaml (the Mesmer weights too)
BASE_MODEL_FOLDERS = {"Mesmer_model"}    # SPACEc's Mesmer weights: used by every segmentation version, not an ID


def trained_models(models_dir):
    """{model ID: folder} of the trained models in ``models_dir``: every sub-folder except the base Mesmer
    weights (Mesmer_model) and names starting with '.' or '_'. The folder name is the ID (e.g. seg_epith_v001)."""
    d = Path(models_dir)
    if not d.is_dir():
        return {}
    return {p.name: p for p in sorted(d.iterdir())
            if p.is_dir() and p.name not in BASE_MODEL_FOLDERS and not p.name.startswith((".", "_"))}


def seg_model_ids(merged, path):
    """The segmenter IDs a region's seg_model may name: the segmentation version names of settings.yaml, then
    the trained models in models/ next to it (one folder per model, the folder name is the ID). Stops if a
    folder has a version's name (the ID would be ambiguous)."""
    versions = [str(v) for v in (merged["segmentation"]["versions"] or {})]
    folders = trained_models(Path(path).parent / MODELS_DIR)
    bad = [f for f in folders if ID_SEP in f]
    if bad:
        raise SettingsError(f"{path}: model folder(s) {bad} in {Path(path).parent / MODELS_DIR}: no '{ID_SEP}' in a "
                            f"seg_model ID ('{ID_SEP}' separates region and seg_model in the file names): rename.")
    both = sorted(set(versions) & set(folders))
    if both:
        raise SettingsError(f"{path}: {both} is a segmentation version and a model folder in "
                            f"{Path(path).parent / MODELS_DIR}: rename the folder (a seg_model ID must be unique).")
    return versions + list(folders)


def _check_metadata(merged, path):
    """Check the metadata section and resolve it: {column: spec} with ``allowed`` a tuple of strings (None for
    free text) and ``read_by`` a list; seg_model gets its allowed IDs and its new_rows value (segmentation.active
    if not given). clustering.subset / exclude values of a checked column must be allowed values."""
    from phenalizer.metadata import METADATA_STAGES

    section = merged["metadata"] or {}
    out = {}
    for col, spec in section.items():
        col = str(col)
        where = f"{path}: metadata column '{col}'"
        if not isinstance(spec, dict):
            raise SettingsError(f"{where} must contain 'key: value' lines (description, allowed, ...).")
        bad = sorted(set(spec) - _METADATA_KEYS)
        if bad:
            raise SettingsError(f"{where}: unknown key(s) {bad}. Known: {sorted(_METADATA_KEYS)}")
        spec = dict(spec)
        stage = spec.get("required_before")
        if stage is not None and stage not in METADATA_STAGES:
            raise SettingsError(f"{where}: required_before '{stage}' must be one of {list(METADATA_STAGES)} (or left out).")
        spec["required_before"] = stage
        read_by = spec.get("read_by") or []
        spec["read_by"] = [str(r) for r in (read_by if isinstance(read_by, (list, tuple)) else [read_by])]
        spec["description"] = str(spec.get("description") or "").strip()
        free = spec.get("free_text", False)
        if not isinstance(free, bool):
            raise SettingsError(f"{where}: free_text must be true or false.")
        if col == SEG_MODEL:
            if "allowed" in spec or free:
                raise SettingsError(f"{where}: no allowed list and no free_text: its allowed values are the "
                                    f"segmentation versions and model folders {seg_model_ids(merged, path)}.")
            allowed = tuple(seg_model_ids(merged, path))
            if not allowed:
                raise SettingsError(f"{where}: no segmentation version and no model folder in {MODELS_DIR}/, so no "
                                    "segmenter ID exists for seg_model (add a version under segmentation: versions:).")
            if spec.get("new_rows") is None:
                spec["new_rows"] = merged["segmentation"]["active"]
            if str(spec["new_rows"]).strip().lower() == "default":
                raise SettingsError(f"{where}: new_rows must be an explicit versioned name (e.g. mesmer_v1), "
                                    "not 'default'.")
        else:
            given = spec.get("allowed")
            if free and given is not None:
                raise SettingsError(f"{where}: either allowed: [...] or free_text: true, not both.")
            if not free and not given:
                raise SettingsError(f"{where}: needs allowed: [value, value] or free_text: true.")
            if given is not None and not isinstance(given, (list, tuple)):
                raise SettingsError(f"{where}: allowed must be a list, e.g. [data, control, excluded].")
            allowed = None if free else tuple(str(v) for v in given)
        spec["allowed"] = allowed
        spec["free_text"] = allowed is None
        for key in ("example", "new_rows"):
            v = spec.get(key)
            if v is None:
                continue
            spec[key] = str(v)
            if allowed is not None and spec[key] not in allowed:
                raise SettingsError(f"{where}: {key} '{v}' is not one of the allowed values {list(allowed)}.")
        out[col] = spec
    cl = merged["clustering"]
    for key in ("subset", "exclude"):
        for col, vals in cl[key].items():
            allowed = (out.get(col) or {}).get("allowed")
            bad = [str(v) for v in vals if allowed is not None and str(v) not in allowed]
            if bad:
                raise SettingsError(f"{path}: clustering.{key} {col}: {bad} are not allowed values of the metadata "
                                    f"column '{col}' (allowed: {list(allowed)}).")
    return out


class Settings:
    """The loaded settings. Behaves like a dictionary of sections, plus a few helpers."""

    def __init__(self, path=None):
        self.path = None
        self.data = {}
        self.sections_given = set()
        self.reload(path)

    # ---- loading -------------------------------------------------------------------
    def reload(self, path=None, quiet=True):
        """Read settings.yaml again (after you edited it)."""
        self.path = Path(path).expanduser() if path else (self.path or _find_settings())
        raw = yaml.safe_load(self.path.read_text(encoding="utf-8"))
        self.data = _check_and_merge(raw, self.path)
        self.sections_given = set(raw or {})
        if not quiet:
            print(f"[phenalizer] using settings: {self.path}")
        return self

    def __getitem__(self, section):
        return self.data[section]

    def __contains__(self, section):
        return section in self.data

    def __repr__(self):
        return f"Settings({self.path})"

    def has_section(self, section):
        """True if settings.yaml contains the section itself (not only its defaults).

        Optional steps such as organoid finding (``pdo``) run only when their section is present.
        """
        return section in self.sections_given

    def metadata_spec(self):
        """{column: spec} of the metadata section (empty: no metadata checks). spec: description, read_by,
        required_before, allowed (tuple, None = free text), free_text, example, new_rows."""
        return self.data["metadata"] if self.has_section("metadata") else {}

    @property
    def models_dir(self):
        """projects/<name>/models/: the Mesmer weights (Mesmer_model/) and one folder per trained model."""
        return self.path.parent / MODELS_DIR

    def seg_model_ids(self):
        """The IDs a region's seg_model may name: the segmentation versions, then the trained-model folders."""
        return seg_model_ids(self.data, self.path)

    def seg_model_source(self, model_id):
        """How the segmenter runs a seg_model ID: ("version", name) = Mesmer with that segmentation version's
        membrane settings; ("model", folder) = the trained model in models/<ID>/. Unknown IDs stop."""
        if model_id in (self.data["segmentation"]["versions"] or {}):
            return "version", model_id
        folders = trained_models(self.models_dir)
        if model_id in folders:
            return "model", folders[model_id]
        raise SettingsError(f"{self.path}: seg_model '{model_id}' is neither a segmentation version "
                            f"{list(self.data['segmentation']['versions'])} nor a model folder in {self.models_dir} "
                            f"{list(folders)}.")

    # ---- general -------------------------------------------------------------------
    def output_name(self, name):
        """File name for a plot or table, with the project's run_tag in front if one is set."""
        tag = str(self.data["project"].get("run_tag") or "").strip()
        return f"{tag}_{name}" if tag else name

    def save_copy(self, folder, name="settings_used.yaml"):
        """Write a copy of settings.yaml next to results, so results can be traced to settings."""
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        target = folder / name
        header = f"# Copy of {self.path}\n# written {datetime.now():%Y-%m-%d %H:%M} by phenalizer\n"
        target.write_text(header + self.path.read_text(encoding="utf-8"), encoding="utf-8")
        return target

    # ---- 01 tissue extraction ------------------------------------------------------
    def slide_tables(self, file_path, verbose=True):
        """Translate the per-slide entries (by file name) into the tables the functions expect.

        Parameters
        ----------
        file_path : list of str
            The sorted list of .qptiff paths, exactly as built in the notebook.

        Returns
        -------
        cutoff_table : DataFrame with columns idx, lower_cutoff, upper_cutoff
        region_spec_table : DataFrame with columns idx, region_spec
        """
        import pandas as pd

        slides = self.data["tissue_extraction"]["slides"]
        names = [os.path.basename(p) for p in file_path]
        missing = [s for s in slides if s not in names]
        if missing:
            raise SettingsError(
                f"{self.path}: slide(s) listed under tissue_extraction.slides were not found in the "
                f"data folder: {missing}. Files found: {names}"
            )
        cut_rows, reg_rows, no_entry, no_regions = [], [], [], []
        for idx, name in enumerate(names):
            entry = slides.get(name)
            if entry is None:
                no_entry.append(name)
                continue
            if entry.get("lower_cutoff") is None or entry.get("upper_cutoff") is None:
                raise SettingsError(f"{self.path}: slide '{name}' needs lower_cutoff and upper_cutoff.")
            cut_rows.append({"idx": idx, "lower_cutoff": entry["lower_cutoff"], "upper_cutoff": entry["upper_cutoff"]})
            regions = entry.get("regions")
            if regions is None or str(regions).strip() == "":
                no_regions.append(name)
            else:
                if isinstance(regions, (list, tuple)):
                    regions = ",".join(str(r) for r in regions)
                reg_rows.append({"idx": idx, "region_spec": str(regions)})
        if verbose:
            for name in no_entry:
                print(f"[phenalizer] NOTE: slide has no entry in settings.yaml and is skipped: {name}")
            for name in no_regions:
                print(f"[phenalizer] NOTE: no 'regions' chosen yet for: {name}")
        cutoff_table = pd.DataFrame(cut_rows, columns=["idx", "lower_cutoff", "upper_cutoff"])
        region_spec_table = pd.DataFrame(reg_rows, columns=["idx", "region_spec"])
        return cutoff_table, region_spec_table

    # ---- 04 clustering -------------------------------------------------------------
    def _cell_matches(self, key, obs):
        """One boolean mask per column of clustering.<key>: cells whose value is in the list.

        Values are compared as text. A column that is not in ``obs`` or a value that does not
        occur stops with a message listing what exists.
        """
        masks = []
        for col, values in (self.data["clustering"][key] or {}).items():
            if col not in obs.columns:
                raise SettingsError(
                    f"{self.path}: clustering.{key} column '{col}' is not in the data. "
                    f"Columns: {list(obs.columns)}"
                )
            col_values = obs[col].astype(str)
            present = sorted(col_values.unique())
            wanted = [str(v) for v in values]
            unknown = [v for v in wanted if v not in present]
            if unknown:
                raise SettingsError(
                    f"{self.path}: clustering.{key} values {unknown} do not occur in '{col}'. "
                    f"Values present: {present}"
                )
            masks.append(col_values.isin(wanted).to_numpy())
        return masks

    def cluster_subset_mask(self, obs):
        """Boolean mask of the cells kept by clustering.subset (all True if the subset is empty).

        A cell is kept if it matches every column. Values are compared as text. A column that
        is not in ``obs``, a value that does not occur, or a subset that keeps no cells stops
        with a message listing what exists.
        """
        import numpy as np

        keep = np.ones(len(obs), dtype=bool)
        for match in self._cell_matches("subset", obs):
            keep &= match
        if not keep.any():
            raise SettingsError(f"{self.path}: clustering.subset {self.data['clustering']['subset']} keeps no cells.")
        return keep

    def cluster_exclude_mask(self, obs):
        """Boolean mask of the cells kept after clustering.exclude (all True if exclude is empty).

        Applied after the subset, so ``obs`` holds the subset cells only. A cell is left out if
        it matches any column. The same checks as for the subset: unknown columns or values
        stop with a message, and so does an exclude that leaves no cells.
        """
        import numpy as np

        drop = np.zeros(len(obs), dtype=bool)
        for match in self._cell_matches("exclude", obs):
            drop |= match
        if drop.all():
            raise SettingsError(f"{self.path}: clustering.exclude {self.data['clustering']['exclude']} leaves no cells.")
        return ~drop

    def with_run_label(self, name):
        """File or folder name with clustering.run_label added before the extension (unchanged if empty).

        ``adata_flowSOM_1.5_meta10.h5ad`` -> ``adata_flowSOM_1.5_meta10_pdo_zall.h5ad``
        """
        label = self.data["clustering"]["run_label"]
        if not label:
            return name
        for ext in (".h5ad", ".csv", ".yaml", ".png", ".pdf"):
            if name.endswith(ext):
                return f"{name[: -len(ext)]}_{label}{ext}"
        return f"{name}_{label}"

    def clustered_h5ad_name(self):
        """File name of the clustered AnnData that notebook 04 writes to output/."""
        cl = self.data["clustering"]
        return self.with_run_label(f"adata_{cl['algorithm']}_{cl['resolution']}_meta{cl['n_meta']}.h5ad")

    # ---- 02 segmentation -----------------------------------------------------------
    def segmentation_version(self, version=None):
        """Name of the segmentation version in use (the active one unless you name another)."""
        seg = self.data["segmentation"]
        version = version or seg["active"]
        if version not in seg["versions"]:
            raise SettingsError(f"{self.path}: no segmentation version '{version}'. Available: {list(seg['versions'])}")
        return version

    def membrane_config(self, version=None):
        """{channel: (low percentile, high percentile, weight)} of a segmentation version."""
        entry = self.data["segmentation"]["versions"][self.segmentation_version(version)]
        return {ch: tuple(v) for ch, v in (entry.get("membrane") or {}).items()}

    def global_threshold(self, version=None):
        """(low, high) threshold of the combined membrane signal of a segmentation version."""
        entry = self.data["segmentation"]["versions"][self.segmentation_version(version)]
        value = entry.get("global_threshold")
        return tuple(value) if value is not None else None

    def membrane_recipe(self, version=None):
        """The checked membrane recipe of a segmentation version (phenalizer.membrane): what every 02 step uses.

        dict version, source, membrane {channel: (low, high, weight)}, global_threshold (low, high), fingerprint.
        Stops on a missing global_threshold, an empty membrane list or values out of range.
        """
        from phenalizer import membrane   # numpy only; imported here like metadata (no import cycle)
        version = self.segmentation_version(version)
        try:
            return membrane.make_recipe(self.membrane_config(version), self.global_threshold(version),
                                        version=version, source=self.path)
        except membrane.MembraneRecipeError as e:
            raise SettingsError(str(e)) from None

    def save_segmentation_record(self, folder, version=None):
        """Write the segmentation version used (name, note, values) next to segmentation results.

        Kept per version, so results segmented with different versions can be told apart.
        """
        version = self.segmentation_version(version)
        entry = self.data["segmentation"]["versions"][version]
        record = {
            "settings_file": str(self.path),
            "written": f"{datetime.now():%Y-%m-%d %H:%M}",
            "segmentation_version": version,
            "note": entry.get("note", ""),
            "nuclei_channel": self.data["segmentation"]["nuclei_channel"],
            "diameter": self.data["segmentation"]["diameter"],
            "global_threshold": list(self.global_threshold(version) or []),
            "membrane": {ch: list(v) for ch, v in self.membrane_config(version).items()},
            "membrane_recipe": self.membrane_recipe(version)["fingerprint"],
        }
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        target = folder / f"segmentation_{version}.yaml"
        target.write_text(yaml.safe_dump(record, sort_keys=False, allow_unicode=True), encoding="utf-8")
        return target

    def diff_versions(self, old, new):
        """Print what changed between two segmentation versions."""
        a_mem, b_mem = self.membrane_config(old), self.membrane_config(new)
        print(f"Segmentation {old} -> {new}")
        ga, gb = self.global_threshold(old), self.global_threshold(new)
        if ga != gb:
            print(f"  global_threshold: {ga} -> {gb}")
        for ch in sorted(set(a_mem) | set(b_mem)):
            if ch not in a_mem:
                print(f"  + {ch}: {b_mem[ch]}")
            elif ch not in b_mem:
                print(f"  - {ch}: was {a_mem[ch]}")
            elif a_mem[ch] != b_mem[ch]:
                print(f"  ~ {ch}: {a_mem[ch]} -> {b_mem[ch]}")
        if ga == gb and a_mem == b_mem:
            print("  no differences")


settings = Settings()
print(f"[phenalizer] using settings: {settings.path}")
