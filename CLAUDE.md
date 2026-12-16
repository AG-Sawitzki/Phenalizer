# Phenalizer: notes for Claude

Pipeline: PhenoCycler qptiff -> SPACEc (Python) -> AnnData -> Seurat (R, for the R-based group).
Python runs on two machines (HPC and WSL Ubuntu); everything is developed in this repo.
Formal statistics happen in R; Python ends at tables and descriptive plots.
Last updated 2026-12-10.

## Environment
- Conda/micromamba env: `spacec`. Run everything in it (`micromamba run -n spacec python ...` on WSL).
- Package is installed editable: `pip install -e . --no-deps` (dependencies are in envs/, not pyproject.toml).
- Do not install or upgrade packages without asking; SPACEc/deepcell/TF versions are pinned on purpose.
- Mesmer runs on CPU. The HPC compute nodes cannot download the Mesmer model. It is looked up in
  `mesmer_model_dir` of the config file (one folder per machine, holding `Mesmer_model/MultiplexSegmentation`),
  else in `models/` of the project folder (copy from `projects/test_run/models`, not tracked by git).
  `segmentation.check_mesmer_model` stops before any region is segmented if it is missing (02.1/02.2 test cell,
  `segmentation.segment_regions`, `tools/hpc/segment.sbatch`).

## Settings design (one settings.yaml per project)
- `projects/<name>/settings.yaml` holds every project value (channels, cut-offs per slide,
  membrane markers, filters, clustering, PDO finding, annotation). The code contains no project values.
- `phenalizer/settings.py` reads it: `PHENALIZER_SETTINGS` env var, else `settings.yaml` in cwd.
  Every section has DEFAULTS; a missing key falls back to the default, an unknown section or
  misspelled key raises `SettingsError`. A new section or key must be added to DEFAULTS, and its
  absence must leave results unchanged (new options are off by default).
- Sections: `project`, `asinh` (`cf`, cofactor 150), `tissue_extraction`, `segmentation` (named
  versions, never edited; `active`), `preprocessing`, `clustering`, `pdo` (organoid projects),
  `annotation` (not checked yet), `metadata` (the metadata.csv columns; keys are column names).
- Order at the start of `04`: `clustering.subset` (keep cells by obs values) -> `clustering.exclude`
  (drop cells) -> `clustering.normalisation` -> cluster.
  - `normalisation.method: legacy` (also when the key is absent): X = per-region z-score from 03.1,
    as before. Used when the data is not subset before clustering.
  - `method: zscore`: z-score of `layers["asinh"]` over the cells left after subset/exclude;
    `scope: all | unique_region | <obs column>`. `method: none`: cluster on asinh as is.
  - `clustering.run_label` goes into the 04 output names, so several runs per project don't overwrite
    each other; `settings.clustered_h5ad_name()` gives the file name.
- Extractor v2 (`phenalizer/extract.py`, notebook 01), off by default: `tissue_extraction.reader: tiles`
  (decode only the tiles of each region; an unreadable tile is zeroed and listed in
  `<slide>_corrupt_tiles.csv`, instead of zeroing the page in every region), `numbering: rows` (left to
  right, top to bottom; `row_gap`), `region_map: true` (`<slide>_region_map.png`, `<slide>_region_offsets.csv`).
  `region_preview: true`: right after detection (before extraction) `<slide>_region_preview.png/.csv`: crop boxes at
  `padding` on the slide, tissue extent and watershed mask edges, overlapping boxes red: for choosing `padding`.
  `merge_overlapping: true` merges regions with overlapping boxes into one (lowest number). Off by default
  and keep it off unless the pieces belong together: merged pieces cannot be told apart in the data, and
  cell-cell distances would include distances across the tear (bias in the direction of the tear).
- Membrane image for Mesmer: one recipe, one function (`phenalizer/membrane.py`, since 2026-12-02). The recipe is
  the active segmentation version (`settings.membrane_recipe()`: `membrane` clip percentiles + weights,
  `global_threshold` as fractions, required; a fingerprint of the values). `membrane.combine_membrane` builds the
  image for the setup preview, "preview all", the test segmentation, the batch run and the mask plots;
  `utils.install_membrane_recipe` replaces SPACEc's combine_channels (a max projection) in its three places, and
  `batch_segment_pickle_plot_then_store(..., recipe=)` installs it before every region, the first included (the old
  patch cell, without global_threshold, is gone). 02.1/02.2 cells re-read settings.yaml and stop
  (`membrane.check_unchanged`) if it no longer gives the recipe of the setup cell; the test segmentation checks
  that Mesmer got the preview's image (md5). The fingerprint is printed, in every preview figure and in
  `segmentation_<version>.yaml` (`membrane_recipe`). Old arguments (membrane_config, threshold_...) are refused.
  Tests: `tests/test_membrane.py` (byte-identical to the old batch/preview code).
- Staging of the crops: config key `extract_stage_path` (optional). Notebook 01 then writes to it
  (`tissue_extract_write_dir_01`), all later notebooks read `tissue_extract_dir_01`. Hand over the checked
  crops with `tools/handover_crops.py` (copy, sha256 per file, manifest; stops if old files of the slide are
  still in the final folder). TopGut: staging on scratch (`/data/cephfs-1/scratch/...`, 10 TB, purged after
  13 days; work has only 1 TB), handover to `qptiff/01_tissue_extract` on cephfs-2: there, not on work.
  Region numbers in `slides: regions:` belong to the numbering in use.
- Crop manifest `<slide>_handover.csv` (since 2026-12-10) = the slide's current crops and how they were made: file,
  bytes, sha256 (whole file; the only columns segstate reads), then `extract.RECORD_COLUMNS` (region_id, box y0/x0/h/w,
  per slide: normalise, cut-offs, sigma, downscale_factor, padding, channels, regions spec, glass level/anchor, qptiff,
  settings sha256, code commit, written_at); the handover carries them over and adds handed_over_at. The crop cell
  renames files of regions it no longer writes to `<name>.stale` (never deletes; a region written again drops its
  .stale); a .tif not in its slide's manifest is `stale` in segstate (never segmented, listed). No manifest: as before.
- OME-TIFFs for QuPath/Fiji: `phenalizer/ome.py`, `tools/region_to_ome.py` (SLURM: `tools/hpc/ome_convert.sbatch`).
  Crops are only read; output `<out-root>/<slide>/<unique_region>.ome.tif` + `.json` sidecar (slide offset,
  pixel size, channels, verified). Colours: `projects/<name>/channel_colors.csv` (DAPI always blue).
  Display ranges for QuPath: `<unique_region>.display.json` (10th / 99.95th percentile per region), written by
  `region_to_ome.py` with each conversion or by `tools/display_ranges.py`, set by `create_projects.groovy` / `apply_display_ranges.groovy`.
  QuPath scripts in `tools/qupath/`; classes `<layer>: <label>`, exported as `class: "<layer>:<label>"`.
  Classes per project: `projects/<name>/qupath_classes.csv` (layer, label, colour, draw area|line, cut_graph,
  row order = overlap rule); no file = built-in scheme = the TopGut file. `--classes` in the import and hop tools.
  See docs/EXTERNAL_TOOLS.md.
- Background mask (glass/air): `phenalizer/background.py`, `tools/background_mask.py` -> `<unique_region>.background.geojson`,
  imported as layer `background: auto` by `tools/qupath/import_objects.groovy`; max channel z < glass median + 6 MAD,
  > 4 µm from cell masks; lowest in the hierarchy (`hops.SUBORDINATE_LAYERS`): in the hop graph it counts only outside
  every other drawn area and never cuts an edge that crosses a tear line (applied at hop time, the QuPath layer stays
  the plain mask). Tests: `tests.test_background`, `tests.test_hops`. See docs/updates/2026-11-28_background_mask.md.
- QuPath annotations -> cells: `phenalizer/annotations.py`, `tools/import_annotations.py` (writes an h5ad copy
  with `ann_*` obs columns, `uns["annotations"]`, CSVs, QC PNGs). Tears are lines; pieces come from splitting
  the cells along them (no tear = one piece). Tests: `python -m unittest tests.test_annotations`.
- Hop distances: `phenalizer/hops.py`, `tools/compute_hops.py` (Delaunay graph, edges through drawn lumens cut,
  BFS hops to target cells, -1 = unreachable, -2 = excluded: cells in `exclude` areas leave the graph and the
  areas cut it like lumens, `--keep-excluded` off; Euclidean distance only within a piece). Tests: `tests.test_hops`.
- PDO finding: `phenalizer/pdo.py`, run from `projects/<name>/project_notebooks/PDO_finding.ipynb`.
- Segmentation per region (since 2026-12-02, `phenalizer/segstate.py` + `phenalizer/segmentation.py`): one function
  for 02.1's batch cell, 02.2 and `tools/segment_regions.py` (list / run / run-local / submit / status;
  `tools/hpc/segment.sbatch`, one array task per region, run from the project folder: config, settings and, without
  `mesmer_model_dir`, models/Mesmer_model).
  Each region's segmenter = its seg_model (metadata.csv via `metadata.seg_models` when settings.yaml has a metadata
  section, else `segmentation.active`); `settings.seg_model_source(id)`: a version -> that version's recipe, a
  trained model stops ("not supported yet"). Files carry the ID: `<unique_region>__<seg_model>_features.csv`,
  `masks_` / `overlay_<unique_region>__<seg_model>.npz` (labels only; overlay uint8 at half size, read back at full
  size by `segstate.load_overlay`; no more seg_output pickles with the crop twice, 2026-12-02: a version-2 set
  still in pickle format is out of date), `<...>__<seg_model>_mask_overview/_detail.png`;
  no ID may contain `__` (settings load, model folders, metadata validate). Record `_runner/<unique_region>.done.json`
  (record_version 2): seg_model, recipe fingerprint + values, nuclei_channel/diameter, crop (file, bytes, shape,
  offset from `<slide>_region_offsets.csv`, sha256 from `<slide>_handover.csv` = "manifest", else computed once =
  "computed"; re-hashed only when size/mtime changed), channel file sha256, host, CPU model, threads, package
  versions. Up to date = all of these match (`segstate.region_status`); only missing / out-of-date regions are
  segmented: staging folder `_runner/_staging/` -> rename when complete -> record -> the region's other sets deleted.
  A failure writes `_runner/<region>.failed.json` and never falls back to an old set; two complete sets = `doubled`,
  stop and ask. `segmentation_<version>.yaml` per version used. 03.1 runs the same check first
  (`segstate.files_for_03`: every crop of the settings' slides up to date, else stop with the list) and takes
  seg_model_used from the record. Legacy mode: old names + no version-2 record + no metadata section (Pim_mainrun,
  TopGut_Secondments_Pim, old test_run references) are read as before with a warning naming the project; no
  migration. Readers of the files: `segstate.region_sets` / `features_path` / `find_set` (compare_runs
  `--map-legacy` for a new run vs an old reference). SLURM resources: optional `segmentation.slurm` (partition,
  constraint, threads, mem, time; `submit` builds the sbatch command); `status` checks one CPU model and one thread
  count over the array. Masks are compared with `compare_runs.py --masks`. Tests: `tests/test_segstate.py`.
- Machine paths are separate: `phenalizer/directories.py` reads `PHENALIZER_CONFIG`, then config.yaml
  in cwd, then config.hpc.yaml if /data/cephfs-1 exists, else config.wsl.yaml.
  HPC: raw data on cephfs-2, scratch on cephfs-1 (purged after 13 days); final results go to work.
  Config key `results_path` (old name `scratch_path`, still read with a note): segmentation, preprocessing,
  clustering and output go there, crops to `data_path/01_tissue_extract`; absent = everything under `root_path`.
  The HPC region jobs need `extract_stage_path` with it (scratch; `results_path` is not used for crops).
  Masks (`pickle_dir`) are in `02_segmentation/04_Mesmer_segmentation_results` in both layouts (since 2026-12-16):
  existing HPC projects move `<old>/04_Mesmer_segmentation_results` into `02_segmentation/` when they switch
  (status shows "partial" otherwise).
- Notebooks 01-04 (with 03.2) in `notebooks/` are the masters. The copies in `projects/*/` are made by
  `python3 tools/sync_notebooks.py` (`--check` reports drift). Never edit a pipeline notebook inside a
  project folder. Project-specific analyses go to `projects/<name>/project_notebooks/` (not synced).
- Metadata (`phenalizer/metadata.py`): 03.1 reads `root_path/metadata.csv` (`read_metadata`) and maps it
  by unique_region (`map_metadata`), and keeps a copy as `03_preprocessing/metadata_used_03_preprocessing.csv`.
  Nothing numeric in 03.1 depends on it, so new metadata goes into the saved 03.1 output with
  `03.2_update_metadata.ipynb` (diff first, then apply) or `tools/remap_metadata.py --h5ad --metadata [--apply]`;
  no 03.1 rerun. The re-mapped file keeps its name (04 reads it unchanged); the old one becomes
  `<name>.before_remap_<YYYYMMDD-HHMM>.h5ad`. A changed column used by `clustering.subset`, `.exclude` or
  `.normalisation.scope` means: rerun 04. On a clustered/PDO AnnData only label changes are allowed
  (otherwise refused: rerun 04 from the re-mapped 03.1 output). Self-test: `python tools/test_metadata.py`.
- Live metadata.csv (`phenalizer/metadata_sheet.py`): `root_path/metadata.csv` is the project's only metadata
  file from extraction on. a) 01 with `tissue_extraction.metadata_csv: true` (default false) creates it: one
  row per extracted region (region offsets), `qptiff_file, region, unique_region` (help only; 03.1 makes its
  own and warns if it disagrees) and the managed columns `tissue_type, seg_model, region_type`
  (`MANAGED_COLUMNS` in metadata.py: read_metadata keeps them even when empty, so they are in
  uns["metadata_columns"] from the start and 03.2 shows a filled value as `<empty> -> value`).
  `seg_model` (was seg_category until 2026-12-01; an empty old column is dropped, a filled one stops) = the
  segmenter ID for the region: a segmentation version name (e.g. mesmer_v1) or later a trained model's ID. Next to it
  `metadata_origin.json` (01 made it; separator, encoding) and `metadata_regions.csv` (box x, y, w, h per
  unique_region). A later 01 run only adds regions and missing managed columns; it maintains only a master it
  made (origin file): a hand-made metadata.csv (Pim_mainrun, test_run, KFO, ITCAIM) is never written, the
  missing regions are listed. Same number with another box (re-extraction with other numbering) stops 01,
  prepare and the merge. b) `annotation_trial.sh prepare <TMA>`: `download/<TMA>_metadata.csv` = a copy of the
  slide's rows. c) `copy-uploads <TMA>`: `upload/<TMA>_metadata.csv` checked, merged (empty cells filled, new
  columns/regions added, a filled value never overwritten: conflict, master kept, exit 1).
  Every write of the master (01, copy-uploads; `tools/metadata_sheet.py master|merge` by hand): flock on
  `metadata.csv.lock`, refused if the file changed since it was read or `~$metadata.csv` (Excel) exists,
  backup `metadata.csv.bak_<YYYYMMDD-HHMM>`, report `metadata_merge_<TMA|01>_<stamp>.csv`, the master's own
  separator and encoding kept. Nothing else writes it (03.1/03.2/remap read it; 03.1 and 03.2 write copies).
  A clustering.subset column that is empty somewhere or missing (dropped as all-empty) stops 03.1/03.2.
  `make_metadata_template.py --check` (Excel dates or "7.0" as region, region_type values, changed
  separator/encoding of a 01-made master). Tests: `tests/test_metadata_sheet.py`.
- Metadata columns in settings.yaml (`metadata:` section, data dictionary; absent = no checks, as before):
  per column description, read_by, required_before (segmentation_round2 | preprocessing | clustering), allowed
  list or `free_text: true`, example, new_rows (value 01 writes into every empty cell). seg_model takes no list:
  its allowed values are the segmentation version names + the trained-model folders in projects/<name>/models/
  (folder name = ID; not Mesmer_model; `settings.seg_model_source(id)`);
  new_rows defaults to `segmentation.active`, never "default". clustering.subset/exclude values of a listed
  column must be allowed (settings load stops). `phenalizer.metadata.validate(df, settings, stage)`: exact match
  (case, spaces) with the nearest allowed value named, seg_model never empty, columns needed before the stage
  filled, subset columns filled; stops with region + column + value + suggestion. Called by
  `make_metadata_template.py --check --settings`, copy-uploads (`metadata_sheet.py merge --settings`; an upload
  is checked for values only), 03.1 (`check_metadata_03`), 03.2 (`preview_remap` stop list, `remap_metadata`)
  and the segmenter's model selection (`metadata.seg_models(meta, settings, regions)`, used by segstate). 01 (and `metadata_sheet.py master --settings`) adds the section's columns, fills new_rows,
  writes `metadata_columns.txt` next to metadata.csv; `prepare` copies it into README.txt (METADATA COLUMNS).
  03.1 writes obs["seg_model_used"] from the segmentation records (`_runner/<unique_region>.done.json`, field
  seg_model; legacy folders: the one `segmentation_<version>.yaml` of segmentation_dir_02) and lists the
  regions where seg_model != seg_model_used ("re-segment these"); 03.2 says so when seg_model changes.
  annotation_trial.sh uses `$SETTINGS` (conf), else projects/$PROJECT/settings.yaml, else settings.draft.yaml,
  of the checkout it is run from (TopGut: settings.yaml on project/TopGut_mainrun; main still has the draft).
  Tests: `tests/test_metadata_columns.py`.
- Notebook files are written in Jupyter's own format (JSON, sorted keys, indent 1, trailing newline);
  every new cell gets an `id` (nbformat 4.5; 01 is 4.4: no ids there). Edit a notebook on one machine at a time.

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
  `qptiff_file`, `region`, the metadata columns from `metadata.csv`, cluster columns;
  `bright_flag` (1 = above the noise_quantile cut-off, 0 = not) only with `preprocessing.bright_cells: flag`.
  Metadata columns can be re-mapped later (03.2); the clustering may then be older than the metadata.
- `uns`: `channel_order` (03.1: the project's channel names in column order, as in the channel files),
  `metadata_columns`, `subsample` (03.1: max_cells, seed = `preprocessing.subsample_seed`, n_before, n_after),
  `cluster_subset`, `normalisation`, `metadata_remap` (only after a re-mapping:
  `{"001": {date, path, md5 of the csv, changed_regions {column: [unique_region]}, added_columns,
  removed_columns}, "002": ...}`; in a PDO file `PDO_table`'s metadata columns are re-mapped too).
- Marker names use dots in the AnnData (`Tn.antigen`), spaces in CSVs and channelnames.txt.
- Older files: no asinh layer (use `phenalizer.preprocessing.asinh_layer_from_features`), X = per-region
  z-score taken before the noise filter, cell names repeat across regions (match by region and x/y).
- Region TIFFs: page k = k-th channel column of the feature table.
- **Channel order is per slide, not global.** TopGut TMA1/TMA2 have pages 62-95 in another order than TMA3-10
  (Caveolin moved to the end after TMA2; docs/updates/2026-11-30_channel_order.md). The only source of channel
  names is `<slide>_channelnames.txt` per qptiff in data_path (line k = `<Biomarker>` of full-resolution page k),
  written by notebook 00 / `tools/write_slide_channelnames.py` (`phenalizer/channels.py`). Every reader takes a
  region's names from its slide's file: 01 (tissue channels -> pages per slide), 02.1 (membrane preview, SPACEc
  `channel_file` per region), 03.1, OME-TIFFs. Never read channels by index or from one file for all slides.
  All slides of a project must have the same marker set (`channels.check_marker_sets`, else stop). 03.1 aligns
  the feature columns by name into the project order (page order of most slides; `03_preprocessing/channel_order.csv`).
  There is no single `channelnames.txt` in the pipeline any more (tests/test_no_old_inputs.py). Checks:
  `tools/check_ome_channels.py` (OME sidecars), `tools/audit_feature_order.py` (old feature tables).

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
  - bright cells: `preprocessing.bright_cells` (per region, `noise_quantile`): `remove` (default) drops
    them in 03.1; `flag` keeps them with `obs["bright_flag"]` (1/0). For TopGut: cluster the flagged cells
    separately first, then drop noise with `clustering.exclude: {bright_flag: [1]}`, so that a usable cluster
    (e.g. eosinophils) is not deleted;
  - 03.1 options, off by default: `preprocessing.qc2_markers` (QC2 plots only these; `[]` skips QC2),
    `preprocessing.subsample_seed` (42; separate from `clustering.seed`, recorded in `uns["subsample"]`);
  - normalise again after every removal of cells (the normalisation step in 04);
  - empty metadata values only warn (listed at the end of 03.1 and in 03.2); they stop 03.1/03.2 only
    when the column is used by `clustering.subset`, because 04 would leave those cells out silently;
  - cell filters are per project on purpose (organoids and FFPE tissue differ).
