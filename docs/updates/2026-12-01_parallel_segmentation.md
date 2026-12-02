# Update 2026-12-01: segmentation on SLURM (one task per region)

For: the master planning session and whoever runs TopGut segmentation round 1.

## What it is

`tools/segment_regions.py` + `tools/hpc/segment.sbatch` (branch `feature/parallel-segmentation`, from main e4cfd28).
Notebook 02.1's batch cell, one region per SLURM array task:

* `list --out L [--slides TMA2 TMA5] [--regions <unique_region> ...] [--todo]`: the crops of the slides in
  settings.yaml (other .tif in the crop folder are listed as ignored), checked against `<slide>_region_offsets.csv`
  and against the region's slide file (nuclei + membrane channels present; the notebook skips a missing membrane
  channel silently). Also writes `segmentation_<version>.yaml` and the settings copy, as the notebook does.
* `run --region-list L --task-id N`: `utils.membrane_channel_setup` (preview PNG) and
  `utils.batch_segment_pickle_plot_then_store` with exactly the notebook's arguments. Same files as the notebook,
  plus `02_segmentation/_runner/<region>.done.json` (version, settings md5, cells, seconds, peak RSS, host), written
  last. Done = marker + features.csv + both pickles; done regions are skipped; a region done with another
  segmentation version stops the task (never two versions in one folder).
* `status --region-list L --logs DIR`: done / partial / not started per region, the TASK_RESULT of its log and its
  last error line, time and memory of the done ones. Exit 1 if any region is not done.
* `compare_runs.py --masks`: also compares the Mesmer label images (masks, masks_nuclei) of the pickles.
* `check_feature_pages.py`: feature column vs the mean of that marker's own page over each cell mask.

## One intended difference from the notebook

In the notebook the batch function swaps in its membrane combination (per-channel clip + weights, then the combined
signal clipped to `global_threshold`) only after the first region of the batch is segmented. The first region is
segmented with the patch cell's version: no `global_threshold`, normalised by its max. The runner gives every region
the batch version (`patch_before_first=True`, new argument, default False = the notebook unchanged), which is what
all membrane previews show. To decide: the same in the notebook (changes test_run's first region, reg004).

**Superseded 2026-12-02** (fix/membrane-combine, docs/updates/2026-12-02_membrane_recipe.md): the notebook does the
same now (one recipe, installed before every region); `patch_before_first` is gone and the runner passes
`recipe=settings.membrane_recipe()`. The fixed notebook and this runner agree on all 19 test_run regions.

## Check on test_run (WSL, 2026-12-01)

Notebook 02.1 from main e4cfd28 (nbconvert, 21 min) vs the runner (one fresh process per region, sequential),
same crops (D: test_run/01_tissue_extract), same per-slide channel file:

* 18 of 19 regions identical (feature tables and masks); the file sets are equal except the notebook's optional
  `check_features.csv` (its "test the preview region" cell) and the runner's `_runner/*.done.json`.
* reg004 (the notebook's first batch region) differs: 18,972 vs 18,876 cells, 5.5 M mask pixels. Explained in
  full: reg004 run with the notebook's patch cell (cell 5c71f3ca, exec'd verbatim) and `patch_before_first=False`
  gives **RESULT: IDENTICAL** (features and masks), so the difference is the first-region quirk, nothing else.
  This also covers the default path of the changed batch function.
* Runner: 0.9 min median, 2.2 max per region; peak RSS 4.6 GB median, 6.8 GB max (test_run crops: 32 channels,
  0.1-1.3 GB). Pickles: 22 GB for 19 regions (seg_output = about 2x the crop).
* 124 unit tests OK.

## HPC

See the sbatch header. For TopGut: PROJECT = `Phenalizer_topgut/projects/TopGut_PCF_analysis` (settings.yaml,
config.hpc.yaml, models/Mesmer_model), submitted from a worktree of this branch (WT = its code). A test run in
another folder: `PROJECT_CONFIG=<config.yaml>` with `root_path`/`scratch_path` = the test folder and `data_path` =
the qptiff folder (its 01_tissue_extract holds the crops).
