"""Project paths, read from the config file of the project you are working in.

Which config file is used (first match wins):

1. the file named in the environment variable PHENALIZER_CONFIG
2. ``config.yaml`` in the current working directory
3. ``config.hpc.yaml`` in the current working directory when running on the HPC
   (detected by the existence of /data/cephfs-1), otherwise ``config.wsl.yaml``

Required keys: ``root_path``, ``data_path``.
Optional keys: ``results_path`` (old name: ``scratch_path``, still read; ``results_path`` wins if both are there),
``extract_stage_path``, ``mesmer_model_dir`` (the folder on this machine that holds
``Mesmer_model/MultiplexSegmentation``: one model folder per machine instead of a copy per project; absent:
``models/`` in the project folder = the working directory, as before. The HPC compute nodes cannot download it).

Folder layout
-------------
* With ``results_path`` (HPC layout): cropped regions go next to the raw data
  (``data_path/01_tissue_extract``); segmentation, preprocessing, clustering and output go to ``results_path``.
* Without ``results_path`` (local layout): everything goes under ``root_path``.

The Mesmer masks (``pickle_dir``) are in ``02_segmentation/04_Mesmer_segmentation_results`` in both layouts. Until
2026-12-16 the HPC layout had that folder next to ``02_segmentation``: move it into ``02_segmentation/`` in existing
projects. Otherwise the layouts are what the per-project ``directories.py`` files did before.

Staging (optional ``extract_stage_path``)
-----------------------------------------
Notebook 01 writes into ``tissue_extract_write_dir_01``: the staging folder if ``extract_stage_path`` is set
(e.g. on scratch: fast, and a broken run never leaves half-written crops in storage), else
``tissue_extract_dir_01``. All later notebooks read from ``tissue_extract_dir_01``. The checked crops are
handed over with ``tools/handover_crops.py`` (copy, sha256 check, then optionally delete the staging copy).
"""
import os
from pathlib import Path

import yaml

HPC_MARKER = Path("/data/cephfs-1")


def _find_config() -> Path:
    env = os.environ.get("PHENALIZER_CONFIG")
    if env:
        path = Path(env).expanduser()
        if not path.exists():
            raise FileNotFoundError(f"PHENALIZER_CONFIG points to a missing file: {path}")
        return path
    cwd = Path.cwd()
    if (cwd / "config.yaml").exists():
        return cwd / "config.yaml"
    machine_file = "config.hpc.yaml" if HPC_MARKER.exists() else "config.wsl.yaml"
    if (cwd / machine_file).exists():
        return cwd / machine_file
    raise FileNotFoundError(
        f"No config file found in {cwd}. Expected config.yaml or {machine_file}. "
        "Start the notebook from its project folder (projects/<name>/), "
        "or set the environment variable PHENALIZER_CONFIG to the config file."
    )


CONFIG_PATH = _find_config()
conf = yaml.safe_load(CONFIG_PATH.read_text())
print(f"[phenalizer] using config: {CONFIG_PATH}")

# Base paths
root_path = Path(conf["root_path"])
data_path = Path(conf["data_path"])
if conf.get("results_path"):
    results_path = Path(conf["results_path"])
    if conf.get("scratch_path"):
        print("[phenalizer] config has results_path and scratch_path (old name): results_path is used")
elif conf.get("scratch_path"):
    results_path = Path(conf["scratch_path"])
    print("[phenalizer] config key scratch_path is now results_path (old name still read)")
else:
    results_path = None
scratch_path = results_path   # old Python name, same value
# Mesmer model folder of this machine; None = models/ in the working directory (the project folder), as before
mesmer_model_dir = Path(conf["mesmer_model_dir"]).expanduser() if conf.get("mesmer_model_dir") else None

# Output directories
if results_path is not None:
    tissue_extract_dir_01 = data_path / "01_tissue_extract"
    segmentation_dir_02 = results_path / "02_segmentation"
    preprocessing_dir_03 = results_path / "03_preprocessing"
    clustering_dir_04 = results_path / "04_clustering"
    output_dir = results_path / "output"
else:
    tissue_extract_dir_01 = root_path / "01_tissue_extract"
    segmentation_dir_02 = root_path / "02_segmentation"
    preprocessing_dir_03 = root_path / "03_preprocessing"
    clustering_dir_04 = root_path / "04_clustering"
    output_dir = root_path / "output"
pickle_dir = segmentation_dir_02 / "04_Mesmer_segmentation_results"   # masks: inside 02_segmentation in both layouts

# Notebook 01 writes here (staging folder if extract_stage_path is set); later notebooks read tissue_extract_dir_01
extract_stage_path = Path(conf["extract_stage_path"]) if conf.get("extract_stage_path") else None
tissue_extract_write_dir_01 = extract_stage_path if extract_stage_path is not None else tissue_extract_dir_01

# Create directories if they don't exist
for directory in (
    tissue_extract_write_dir_01,
    tissue_extract_dir_01,
    segmentation_dir_02,
    preprocessing_dir_03,
    clustering_dir_04,
    output_dir,
    pickle_dir,
):
    directory.mkdir(parents=True, exist_ok=True)
