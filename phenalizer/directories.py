"""Project paths, read from the config file of the project you are working in.

Which config file is used (first match wins):

1. the file named in the environment variable PHENALIZER_CONFIG
2. ``config.yaml`` in the current working directory
3. ``config.hpc.yaml`` in the current working directory when running on the HPC
   (detected by the existence of /data/cephfs-1), otherwise ``config.wsl.yaml``

Required keys: ``root_path``, ``data_path``.
Optional keys: ``scratch_path``; ``mesmer_model_dir``, the folder that contains
``Mesmer_model/MultiplexSegmentation`` on this machine (default: ``models/`` in the project folder,
i.e. the working directory, as SPACEc does). The HPC compute nodes cannot download the model.

Folder layout
-------------
* With ``scratch_path`` (HPC layout): cropped regions go next to the raw data
  (``data_path/01_tissue_extract``); everything else goes to scratch.
* Without ``scratch_path`` (local layout): everything goes under ``root_path``.

Both layouts are exactly what the per-project ``directories.py`` files did before.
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
scratch_path = Path(conf["scratch_path"]) if conf.get("scratch_path") else None
# Mesmer model: one folder per machine if set, otherwise models/ in the project folder (as before)
mesmer_model_dir = (Path(conf["mesmer_model_dir"]).expanduser() if conf.get("mesmer_model_dir")
                    else Path.cwd() / "models")

# Output directories
if scratch_path is not None:
    tissue_extract_dir_01 = data_path / "01_tissue_extract"
    segmentation_dir_02 = scratch_path / "02_segmentation"
    preprocessing_dir_03 = scratch_path / "03_preprocessing"
    clustering_dir_04 = scratch_path / "04_clustering"
    output_dir = scratch_path / "output"
    pickle_dir = scratch_path / "04_Mesmer_segmentation_results"
else:
    tissue_extract_dir_01 = root_path / "01_tissue_extract"
    segmentation_dir_02 = root_path / "02_segmentation"
    preprocessing_dir_03 = root_path / "03_preprocessing"
    clustering_dir_04 = root_path / "04_clustering"
    output_dir = root_path / "output"
    pickle_dir = segmentation_dir_02 / "04_Mesmer_segmentation_results"

# Create directories if they don't exist
for directory in (
    tissue_extract_dir_01,
    segmentation_dir_02,
    preprocessing_dir_03,
    clustering_dir_04,
    output_dir,
    pickle_dir,
):
    directory.mkdir(parents=True, exist_ok=True)
