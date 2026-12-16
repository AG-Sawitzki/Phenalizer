# 2026-12-02 Segmentation: the seg_model contract, records, 02.2 as the runner's front end

Branch `feature/parallel-segmentation` (from 8a20298). Decisions: Matthias, 2026-12-01/02 (see the brief of that day).

## 1. What a region's segmentation is now

* **Model per region.** With a `metadata:` section in settings.yaml the segmenter takes each region's `seg_model`
  from `root_path/metadata.csv` (`metadata.seg_models`: validated first, stops with region + value + nearest
  allowed value); without one (test_run, Pim_mainrun, KFO, ...) every region gets `segmentation.active`.
  `settings.seg_model_source(id)`: `("version", v)` -> Mesmer with version v's membrane recipe
  (`settings.membrane_recipe(v)`); `("model", folder)` -> stops: trained models are not supported yet.
* **File names carry the ID**, one set per region, no archive:

  | File | Name |
  |---|---|
  | features | `02_segmentation/<unique_region>__<seg_model>_features.csv` |
  | pickles | `pickle_dir/seg_output_<unique_region>__<seg_model>.pickle`, `overlay_<...>.pickle` |
  | mask PNGs | `03_Mesmer_segmentation_masks/<unique_region>__<seg_model>_mask_overview.png` (+ `_mask_detail.png`) |
  | record | `02_segmentation/_runner/<unique_region>.done.json` (record_version 2) |
  | last failure | `02_segmentation/_runner/<unique_region>.failed.json` (removed by the next success) |

  No seg_model ID may contain `__`: version names and model folders stop the settings load, a metadata value
  stops `validate`.
* **Up to date** (`segstate.region_status`) = the record matches all of: seg_model; crop file, bytes, image shape,
  slide offset (`<slide>_region_offsets.csv`, x/y/w/h), sha256; the version's recipe fingerprint; the sha256 of the
  slide's `<slide>_channelnames.txt`; nuclei_channel and diameter (added: they change the masks too).
  Crop sha256: from `<slide>_handover.csv` (source `manifest`; a manifest size that differs from the file stops),
  else computed once at segmentation time (source `computed`); a later check re-hashes only when the crop's size
  or mtime changed. States: up_to_date, todo, out_of_date (+ reasons), failed, partial, doubled, legacy.
* **Writing** (`segstate.run_region`): only missing or out-of-date regions. The batch function writes into
  `_runner/_staging/<region>__<seg_model>.<pid>/` (same file system), the files are renamed into place when the
  region is complete, the record is written, then every other set of the region is deleted. A failure writes
  `failed.json` and leaves the old set and record as they were; the region stays `failed` (03.1 stops) until a
  run succeeds: never a fallback to the old set. Two complete sets of one region: `doubled`, stop and ask.
* **Several versions in one folder**: `segmentation_<version>.yaml` + settings copy per version used (written by
  `list` and by 02.1's batch cell, not by every SLURM task).
* **Record** also: recipe values, files, cells, seconds, peak RSS, host, CPU model (/proc/cpuinfo), threads
  (OMP / TF env, CPUs available, TensorFlow intra/inter-op), package versions (spacec, deepcell, tensorflow, numpy,
  python), runner (02.1 / segment_regions), settings path + md5, SLURM job/task, finished.
* **Legacy mode**: a folder with old names, no version-2 record and no metadata section is read by 03.1 as before
  with `WARNING legacy mode (project <name>) ...`; no migration. Old names next to new ones, or old names in a
  project with a metadata section, stop. Segmenting into a legacy folder stops (use a new folder).

## 2. Code

| Place | What |
|---|---|
| `phenalizer/segstate.py` (new) | names, record, inventory, crop identity, region_status, run_region, files_for_03, readers (region_sets, features_path, find_set) |
| `phenalizer/segmentation.py` (new) | `segment_regions(ctx, tifs, runner)`: plan (seg_models, recipes, channels), previews + batch with `BATCH_ARGS` (= 02.1's arguments), per region through run_region; `apply_thread_env` |
| `phenalizer/utils.py` | `batch_segment_pickle_plot_then_store(..., name_suffix="")` (default = old names) |
| `phenalizer/settings.py` | `__` refused; `segmentation.slurm` (partition, constraint, threads, mem, time; absent = None = as before) |
| `phenalizer/metadata.py` | `validate`: `__` in seg_model; `segmentation_used`: record v2 `seg_model` |
| `phenalizer/channels.py` | `REGION_RE` accepts `<region>__<seg_model>_features.csv` |
| `phenalizer/pdo.py`, `preprocessing.py` | export_masks, lumen_readout, asinh_layer_from_features find the new names |
| `tools/segment_regions.py` | list (`--out-all`), run, run-local (one process per region), submit (sbatch command from segmentation.slurm), status (+ CPU/thread check) |
| `tools/hpc/segment.sbatch` | OMP/MKL/TF intra threads = THREADS or SLURM_CPUS_PER_TASK, inter-op 2, printed |
| `tools/compare_runs.py` | matches by region + seg_model; `--map-legacy` for a new run vs an old reference |
| `tools/check_feature_pages.py` | region_sets |
| notebook 02.1 | batch cell = `segmentation.segment_regions(..., runner="02.1", previews=False)`; overlay rebuild by set |
| notebook 02.2 | setup/preview/test cells = 02.1's; load runner, list, run (WSL / HPC), status |
| notebook 03.1 | `segstate.files_for_03` first (stops with the list); file pattern; overlays from the check |
| README | "Running segmentation on a cluster" |

## 3. Checks (WSL)

Folders: `~/phenalizer_runs/2026-12-02_seg_model/` (nb21, nb22, q011, twover, smoke); crops linked from
`D:/PCF/Processing/Phenalizer/test_run/01_tissue_extract`, data_path = `~/phenalizer_runs/2026-12-01_runner_check/data`,
run from projects/test_run (models/Mesmer_model), test_run settings.yaml unchanged.

| Check | Result |
|---|---|
| unittest (all; tests/test_segstate.py new, 34) | 217 tests OK |
| 02.1 master (nbclient, 18.0 min) -> nb21; 02.2 master, run cell WSL mode (20.5 min) -> nb22 | 19 of 19 regions, records v2, recipe 20d2ad5c in segmentation_v1.yaml and all 38 records; crop checksums "computed" |
| compare_runs --masks nb21 vs nb22 | RESULT: IDENTICAL (20 tables incl. check_features.csv, 63,825 cells; 19 masks identical) |
| compare_runs --masks --map-legacy nb21 (and nb22) vs `2026-12-01_runner_check/rn` | 19 of 19 tables identical (58,546 cells), 19 of 19 masks identical; RESULT: DIFFERENCES FOUND only because the notebooks' check_features.csv (test segmentation cell) has no counterpart in rn (tables new/old: 20 19) |
| 03.1 + 04 on reg011 alone (q011: reg011's set from nb21) vs today's test_run | 02 reg011 5236 -> 5279 cells; 03 table 5105 -> 5148 cells (+43); 04 5148 cells, labels not comparable cell by cell. As expected (fixed recipe) |
| 03.1 on all 19 (nb21) | 57,093 cells after the filters (02: 58,546); 18 regions without metadata row (test_run's metadata.csv has reg011 only): warnings |
| 04 on all 19 (nb21) | stops in cell 31 (marker x MC heatmap): `linkage(..., metric="correlation")` on an all-zero minmax row -> "The condensed distance matrix must contain only finite values". 04 is unchanged; test_run's 04 had only run on reg011 |
| two-version test (twover: settings copy + metadata section + v2, 3 regions; reg013 v1, reg010 v1, reg020 v2) | per-region recipes (v1 20d2ad5c, v2 4f8db813), names `__v1` / `__v2`, segmentation_v1.yaml + _v2.yaml; status: up_to_date 3, one CPU model + thread count; 03.1 passes, seg_model = seg_model_used |
| reg010 -> v2 in metadata.csv | list: only reg010 out_of_date ("seg_model 'v1' -> 'v2'; recipe 20d2ad5c -> 4f8db813"); 03.1 stops (SegStateError: out_of_date 1); runner re-segments reg010 only, its v1 set deleted; 03.1 passes, seg_model_used v2 |
| legacy mode: `rn` (old names, old done.json, no metadata section) | files_for_03: 19 regions with "WARNING legacy mode (project test_run) ..." |
| crop sha256 on /mnt/d (computed) | 0.3-1 s per crop on test_run (88 MB - 1.3 GB) |

Pickles (task 4): `seg_output_<...>.pickle` = dict img_ref (C x H x W uint16 = the crop), image_dict (the same
channels again, separate arrays, not views), features (DataFrame), masks (int32). So 2x the crop + masks: test_run
22 GB for 10.3 GB of crops. reg011 (2752 x 4544, 5279 cells): pickle 1.65 GB, overlay pickle 150 MB (float32
RGB, 12 B/px); masks as uint32 npz 0.35 MB (0.03 B/px); overlay as uint8 npz 5.3 MB full size, 1.4 MB at 1/2, 0.4 MB
at 1/4. Only 02.1's overlay-rebuild cell needs the images (it could read the crop); compare_runs, check_feature_pages
and pdo.export_masks need only the masks; 03.1 only the overlay.

## 4. 04 cell 31 and the new test_run reference

* 04 cell 31 (marker x metacluster heatmap, minmax, dendrogram order): `linkage(metric="correlation")` is undefined
  for a constant row/column; on the 19 test_run regions MC06 (763 cells) is the lowest for every marker, an
  all-zero column, and 04 stopped before writing its h5ad. Now that axis is ordered with euclidean distance (printed);
  otherwise correlation as before (reg011 alone: flowSOM_1.5 and _meta10 labels identical to the run before the fix).
* test_run (Matthias's OK, 2026-12-02): `02_segmentation`, `03_preprocessing`, `04_clustering`, `output` moved to
  `test_run/old_results/2026-12-02_pre_membrane_fix/`; the nb21 results (02.1 master, 19 regions) copied in.
  `qptiff/<slide>_channelnames.txt` added (byte-identical to the single channelnames.txt, sha256 d227c99b...).
  With test_run's own config: segmentation check 19 regions up to date (seg_model_used v1); compare_runs --masks
  vs nb21 (02 tables, masks, 03 table, 04 labels): RESULT: IDENTICAL. 03.1: 57,093 cells; 04: 10 metaclusters.
  From now on test_run uses the new file names; 02 comparisons go against this reference.

## 5. Slim files, 02.2 sync (Matthias, 2026-12-02)

* Instead of `seg_output_<...>.pickle` (crop twice + masks) and `overlay_<...>.pickle` (float32 RGB):
  `masks_<region>__<seg_model>.npz` (the label image, dtype kept, compressed; `segstate.save_masks` / `load_masks`)
  and `overlay_<region>__<seg_model>.npz` (uint8 RGB, mean of 2 x 2 blocks, + the full size;
  `segstate.load_overlay` returns it at full size by repeating pixels, so cell x/y line up in 03.1's QC plots).
  `utils.batch_segment_pickle_plot_then_store(..., slim=True)` from `segmentation.BATCH_ARGS`; old callers
  (slim=False) keep the pickles. Readers take both formats: 03.1 (one overlay at a time, not all in memory),
  compare_runs (npz vs pickle compares), pdo.export_masks, check_feature_pages, 02.1's legacy overlay-rebuild cell
  (pickle folders only). A version-2 set still in pickle format: `out_of_date` ("old file format"), re-segmented,
  its pickles deleted with the old set.
* `tools/sync_notebooks.py`: 02.2 in CONVERTED, `ONLY_FOR` = test_run and TopGut_PCF_analysis (the other
  projects keep their own 02.2).
* WSL check (`~/phenalizer_runs/2026-12-02_seg_model/slim`, runner `list` + `run-local`, then 03.1 + 04 masters;
  commit f012e64): 19 of 19 up to date, 0.8 min median / 1.8 max per region, peak memory 4.6 GB median / 6.8 GB
  max per process (largest crop 1.3 GB). `compare_runs --masks` + h5ad vs test_run (pickle format): 19/19 tables,
  19/19 masks (npz vs pickle), 03 table (57,093 cells, max abs diff 0) and both 04 label columns identical; the
  only difference listed is test_run's check_features.csv (tables 19 vs 20). 03.1 drew all 38 QC1 + 608 QC2 plots
  from the npz overlays (cells on the outlines as before, checked by eye on reg013).
* Size: masks + overlays 29 MB for the 19 regions (pickles: 22 GB). reg011: masks 0.35 MB, overlay 1.6 MB.
* test_run (still pickles) now reads as out_of_date 19 ("old file format") until its 02 is replaced by the slim
  set (waits for Matthias's OK).

## 6. TopGut round 1 on HPC (2026-12-02/03) and two fixes

* test_run as a SLURM array on HPC (crops from cephfs-2 `qptiff_TopGut_Pim`, settings copy with
  segmentation.slurm): 19 of 19 up to date, 58,546 cells (= WSL), one CPU (Xeon Gold 6240R), 8 threads; 1.8 min
  median / 3.8 max, peak 3.3 / 5.8 GB.
* TopGut round 1 (job 32594398, 438 regions, mesmer_v1 ef204623, cascadelake, 8 threads, 96G): 437 up to date,
  10,804,195 cells; 5.7 min median / 10.5 max, peak 9.2 / 11.5 GB (largest crop 6.9 GB). One failed:
  TMA7 reg021 (704 x 256 px, 37 MB): Mesmer found no cells (max label 0), SPACEc wrote an empty table.
* Fix 1 (Matthias: yes): 0 cells is a valid result when the mask is all zero (record `cells: 0`, up to date;
  `status` lists it; 03.1 leaves it out with a warning; region_type excluded later). An empty table with cells in
  the mask is still a failure.
* Fix 2: `status` took about an hour for 438 regions (checksums came from the manifests, mtimes equal): the crop
  shape was read from each multi-GB TIFF on cephfs-2 every time. Now reused from the record while size + mtime are
  unchanged (like the checksum); `list`/`status` print progress every 100 regions.

## 7. Open

See docs/TODO.md "Segmentation".
