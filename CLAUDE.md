# Phenalizer: notes for Claude

Pipeline: PhenoCycler qptiff -> SPACEc (Python) -> AnnData -> Seurat (R, for the R-based group).
Python runs on two machines (HPC and WSL Ubuntu); everything is developed in this repo.
Formal statistics happen in R; Python ends at tables and descriptive plots.
Last updated 2026-11-25.

## Environment
- Conda/micromamba env: `spacec`. Run everything in it (`micromamba run -n spacec python ...` on WSL).
- Package is installed editable: `pip install -e . --no-deps` (dependencies are in envs/, not pyproject.toml).
- Do not install or upgrade packages without asking; SPACEc/deepcell/TF versions are pinned on purpose.
- Mesmer runs on CPU. The HPC compute nodes cannot download the Mesmer model: every project folder
  needs `models/Mesmer_model/` (copy from `projects/test_run/models`, not tracked by git).

## Settings design (one settings.yaml per project)
- `projects/<name>/settings.yaml` holds every project value (channels, cut-offs per slide,
  membrane markers, filters, clustering, PDO finding, annotation). The code contains no project values.
- `phenalizer/settings.py` reads it: `PHENALIZER_SETTINGS` env var, else `settings.yaml` in cwd.
  Every section has DEFAULTS; a missing key falls back to the default, an unknown section or
  misspelled key raises `SettingsError`. A new section or key must be added to DEFAULTS, and its
  absence must leave results unchanged (new options are off by default).
- Sections: `project`, `asinh` (`cf`, cofactor 150), `tissue_extraction`, `segmentation` (named
  versions, never edited; `active`), `preprocessing`, `clustering`, `pdo` (organoid projects),
  `annotation` (not checked yet).
- Order at the start of `04`: `clustering.subset` (keep cells by obs values) -> `clustering.exclude`
  (drop cells) -> `clustering.normalisation` -> cluster.
  - `normalisation.method: legacy` (also when the key is absent): X = per-region z-score from 03.1,
    as before. Used when the data is not subset before clustering.
  - `method: zscore`: z-score of `layers["asinh"]` over the cells left after subset/exclude;
    `scope: all | unique_region | <obs column>`. `method: none`: cluster on asinh as is.
  - `clustering.run_label` goes into the 04 output names, so several runs per project don't overwrite
    each other; `settings.clustered_h5ad_name()` gives the file name.
- PDO finding: `phenalizer/pdo.py`, run from `projects/<name>/project_notebooks/PDO_finding.ipynb`.
- Machine paths are separate: `phenalizer/directories.py` reads `PHENALIZER_CONFIG`, then config.yaml
  in cwd, then config.hpc.yaml if /data/cephfs-1 exists, else config.wsl.yaml.
  HPC: raw data on cephfs-2, scratch on cephfs-1 (purged after 13 days); final results go to work.
- Notebooks 01-04 in `notebooks/` are the masters. The copies in `projects/*/` are made by
  `python3 tools/sync_notebooks.py` (`--check` reports drift). Never edit a pipeline notebook inside a
  project folder. Project-specific analyses go to `projects/<name>/project_notebooks/` (not synced).
- Notebook files are written in Jupyter's own format (JSON, sorted keys, indent 1, trailing newline);
  every new cell gets an `id`. Edit a notebook on one machine at a time.

## Data model (AnnData from 03.1 / 04, files made since 2026-11-24)
- `layers["asinh"]`: arcsinh(raw / cf) of the kept cells, identical to the feature tables.
  **All intensity levels (boxplots, organoid tables, region means) come from this layer.**
- `X`: what was clustered (see normalisation). Never use it for levels between regions or conditions.
- `layers["zscored_regions"]`: per-region z-score of asinh (with `zscore`/`none` made again over the
  clustered cells; with `legacy` ≈ X from 03.1); `layers["scaled"]`: scanpy scale of X over the
  clustered cells (heatmap).
- 03.1 alone: X = per-region z-score of asinh computed before the noise filter; 04 replaces it unless
  the method is `legacy`.
- Cell names are unique: `<unique_region>_<Mesmer label>` (label = mask label in the segmentation).
- `obs`: `DAPI` (asinh), `x`, `y` (TIFF pixel coordinates; not in obsm), `area`, `unique_region`,
  `qptiff_file`, `region`, the metadata columns from `metadata.csv`, cluster columns.
- `uns`: `metadata_columns`, `cluster_subset`, `normalisation`.
- Marker names use dots in the AnnData (`Tn.antigen`), spaces in CSVs and channelnames.txt.
- Older files: no asinh layer (use `phenalizer.preprocessing.asinh_layer_from_features`), X = per-region
  z-score taken before the noise filter, cell names repeat across regions (match by region and x/y).
- Region TIFFs: page k = k-th channel column of the feature table.

## Statistics
- One value per test unit, never per cell. The test unit is chosen explicitly per analysis:
  organoid, region, or sample (technical reps and repeated cores pooled into one sample), or a whole
  condition pooled into one group.
- Python: descriptive plots and simple tests (Mann-Whitney / Kruskal-Wallis, BH across readouts).
  Formal models (mixed models with sample, passage, region) in R from exported CSVs.

## Verification routine
- `projects/test_run` is the frozen reference. Never change its settings.yaml (no new keys).
- After any change to shared code or master notebooks: run the pipeline on test_run and compare
  with the earlier results. `python tools/compare_runs.py --new <new> --old <old>` (plus
  `--new-h5ad/--old-h5ad` for cluster labels) must end with `RESULT: IDENTICAL` whenever the new
  option is absent from settings.yaml. For PDO changes also check that the PDO ids are unchanged.
  Report `DIFFERENCES FOUND` output verbatim.
- Check result file dates as well: the comparison can't tell a fresh file from an old one.
- Report what breaks before changing anything on a first run.

## Known data issues (TopGut)
- Extraction (01): one corrupt LZW tile each (`ImcdError ... IMCD_LZW_TABLE_TOO_SMALL`): TMA5 page 91
  tile 3247 (damaged at the source, also on D:), TMA2 page 4 tile 5455 (only the HPC copy; the D: copy
  decodes, so the HPC copy was altered in transfer: compare checksums). Find such tiles with
  `tools/check_qptiff_tiles.py`, zeroed channels in region TIFFs with `tools/check_region_pages.py`.
  01 (reader: page) reads whole pages, so one tile loses the page in every region. Details: docs/TODO.md.
- On the HPC, 01 writes region TIFFs to `data_path/01_tissue_extract`
  (/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff/01_tissue_extract).
- qptiff page order: DAPI, then cycles 1-42 in order (within a cycle ATTO550, AF750, Cy5); the blanks
  are H1 (before cycle 1) and H2 (after cycle 42).
- Region TIFFs carry no slide coordinates. `tools/check_region_map.py` finds them on the qptiff (exact to
  the pixel). For TMA2 the region numbers are shifted against the QuPath core order: the cores exported from
  QuPath as reg014 / reg021 are extraction regions reg013 / reg020. The extraction numbers are also not
  row by row (rows 5-8 run e.g. 024 026 023 025 027). Metadata follow the TMA punch map, and region numbers
  are attached afterwards, so check the mapping (region_map.png) before attaching them.
- 3x3 px "specks": exactly 0 in 30-101 of the 101 marker channels while DAPI is normal, ~1000 per core,
  on tissue and glass. An instrument/processing artifact; `phenalizer/eosinophil.py` classifies them
  separately.
- Eosinophils show a thin rim where most channels are exactly 0 (failed background subtraction):
  `phenalizer/eosinophil.py`, `tools/eosinophil_scan.py`.

## Git rules
- Branches: `feature/<topic>` for new functionality, `fix/<topic>` for bug fixes,
  `project/<name>` for project work, `docs/<topic>` for notes. Never commit to main directly;
  merge from a branch.
- Commit in small steps on the branch. Do not push without asking.
- Never commit data, models, outputs or config.yaml (see .gitignore).
- Notebook outputs are stripped by the `stripnb` git filter. If a notebook diff looks huge,
  run `bash tools/setup_git_filter.sh` once per clone.
- The HPC uses the same repo via editable install, so a branch checked out there affects all projects.

## Working style
- Open items: `docs/TODO.md`. Read docs/MIGRATION.md before changing structure; old project folders
  must not be deleted until their project runs from the repo.
- Colours: the BIH palette (Blau #003754, Mineral #009AA9, Gold #9D7220, Lavendel #7876B6,
  Korall #EA5451, Dunkelrot #AF1821, Hellrosa #FFB0AC); otherwise matplotlib's tab20.
- Decisions so far:
  - no spillover compensation;
  - DAPI percentile trim for Mesmer input: planned, diagnosis first;
  - bright cells: removed in 03.1 (`noise_quantile`, per region); a `flag` option is planned for TopGut,
    after which flagged cells are clustered separately and noise is dropped with `clustering.exclude`
    only afterwards, so that a usable cluster (e.g. eosinophils) is not deleted;
  - normalise again after every removal of cells (the normalisation step in 04);
  - cell filters are per project on purpose (organoids and FFPE tissue differ).
