# Phenalizer: notes for Claude

Pipeline: PhenoCycler qptiff -> SPACEc (Python) -> AnnData -> Seurat (R, for the R-based group).
Python runs on two machines (HPC and WSL Ubuntu); everything is developed in this repo.
Formal statistics happen in R; Python ends at tables and descriptive plots.

## Environment
- Conda/micromamba env: `spacec`. Run everything in it (`micromamba run -n spacec python ...` on WSL).
- Package is installed editable: `pip install -e . --no-deps` (dependencies are in envs/, not pyproject.toml).
- Do not install or upgrade packages without asking; SPACEc/deepcell/TF versions are pinned on purpose.

## Settings design (one settings.yaml per project)
- `projects/<name>/settings.yaml` holds every project value (channels, cut-offs per slide,
  membrane markers, filters, clustering, annotation). The code contains no project values.
- `phenalizer/settings.py` reads it: `PHENALIZER_SETTINGS` env var, else `settings.yaml` in cwd.
  Every section has DEFAULTS; a missing key falls back to the default, an unknown section or
  misspelled key raises `SettingsError`. A new section must be added to DEFAULTS with all its keys,
  and its absence must leave results unchanged.
- Machine paths are separate: `phenalizer/directories.py` reads `PHENALIZER_CONFIG`, then config.yaml
  in cwd, then config.hpc.yaml if /data/cephfs-1 exists, else config.wsl.yaml.
  HPC: raw data on cephfs-2, scratch on cephfs-1 (purged after 13 days).
- Notebooks 01-04 in `notebooks/` are the masters. The copies in `projects/*/` are made by
  `python3 tools/sync_notebooks.py` (`--check` reports drift). Never edit a pipeline notebook inside a
  project folder. Project-specific analyses go to `projects/<name>/project_notebooks/`.
- Notebook files are written in Jupyter's own format (JSON, sorted keys, indent 1, trailing newline);
  every new cell gets an `id`.

## Verification routine
- `projects/test_run` is the frozen reference. Never change its settings.yaml.
- After any change to shared code or master notebooks: run the pipeline on test_run and compare
  with the earlier results. `python tools/compare_runs.py --new <new> --old <old>` (plus
  `--new-h5ad/--old-h5ad` for cluster labels) must end with `RESULT: IDENTICAL` whenever the new
  option is absent from settings.yaml. Report `DIFFERENCES FOUND` output verbatim.
- Report what breaks before changing anything on a first run.

## Git rules
- Branches: `feature/<topic>` for new functionality, `fix/<topic>` for bug fixes,
  `project/<name>` for project work. Never commit to main directly; merge from a branch.
- Commit in small steps on the branch. Do not push without asking.
- Never commit data, models, outputs or config.yaml (see .gitignore).
- Notebook outputs are stripped by the `stripnb` git filter. If a notebook diff looks huge,
  run `bash tools/setup_git_filter.sh` once per clone.
- The HPC uses the same repo via editable install, so a branch checked out there affects all projects.

## Working style
- Read docs/MIGRATION.md before changing structure; old project folders must not be deleted until the first-run checklist passes.
- Colours: use the BIH palette if the repo provides one; otherwise matplotlib's tab20 as the notebooks do.
- Decisions so far: no spillover compensation; DAPI percentile trim for Mesmer input;
  bright cells are currently REMOVED in 03.1 (per region, cells above `preprocessing.noise_quantile` of the
  summed z-score). To-do: flag them instead, cluster them, and remove noise only afterwards, so that a
  usable cluster (e.g. eosinophils) is not deleted;
  03.1 writes adata.X = per-region z-scores of arcsinh(raw / asinh.cf), computed before the noise filter,
  and layers["asinh"] = arcsinh(raw / asinh.cf) of the kept cells (layers: zscored_regions ≈ X;
  obs["DAPI"] is asinh). 04 sets X from `clustering.normalisation` after subset and exclude
  (legacy = X from 03.1 unchanged, the default; zscore over all / unique_region / an obs column; none = asinh),
  recorded in uns["normalisation"]; with zscore/none zscored_regions is made again from asinh per region
  over the clustered cells; scaled = scanpy scale of that X over the clustered cells.
  Anything that needs intensity levels (organoid table, boxplots) uses an asinh layer, never X
  (`phenalizer.preprocessing.asinh_layer_from_features` for files from before layers["asinh"]).
  Marker names use dots (Tn.antigen). Cell names are `<unique_region>_<Mesmer label>` from 03.1 on
  (files written before 2026-11-24 have names that repeat across regions: match those by region and position).
  `clustering.run_label` goes into the 04 file names (`settings.clustered_h5ad_name()`).
