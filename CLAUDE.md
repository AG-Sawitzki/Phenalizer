# Phenalizer: notes for Claude

Pipeline: PhenoCycler qptiff -> SPACEc (Python) -> AnnData -> Seurat (R, for the R-based group).
Python runs on two machines (HPC and WSL Ubuntu); everything is developed in this repo.

## Environment
- Conda/micromamba env: `spacec`. Activate it before running anything.
- Package is installed editable: `pip install -e . --no-deps` (dependencies are in envs/, not pyproject.toml).
- Do not install or upgrade packages without asking; SPACEc/deepcell/TF versions are pinned on purpose.

## Config
- Config selection is in phenalizer/directories.py: PHENALIZER_CONFIG env var, then config.yaml in cwd,
  then config.hpc.yaml if /data/cephfs-1 exists, else config.wsl.yaml.
- Paths and settings belong in config files, not hard-coded in notebooks.
- HPC: raw data on cephfs-2, scratch on cephfs-1 (purged after 13 days).

## Git rules
- Never commit data, models, outputs or config.yaml (see .gitignore).
- Notebook outputs are stripped by the `stripnb` git filter. If a notebook diff looks huge,
  run `bash tools/setup_git_filter.sh` once per clone.
- Work on a branch per side-project; do not push to main without asking.
- The HPC uses the same repo via editable install, so a branch checked out there affects all projects.

## Working style
- Read docs/MIGRATION.md before changing structure; old project folders must not be deleted until the first-run checklist passes.
- Report what breaks before changing anything on a first run.
- Decisions so far: no spillover compensation; DAPI percentile trim for Mesmer input; bright cells are flagged, not deleted;
  X layer = asinh-transformed, plus region-wise z-score layers.
