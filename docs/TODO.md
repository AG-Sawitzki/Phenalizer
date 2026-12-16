# To-do

## Pipeline (02 / 03.1)

Ported from `feature/pre-topgut-fixes` onto main on 2026-12-10 (`feature/pre-topgut-port`); all off by default,
test_run 03.1 and 04 IDENTICAL without the new keys:
- `preprocessing.qc2_markers`: QC2 in 03.1 plots only these markers; `[]` (default) skips QC2.
- `preprocessing.subsample_seed` (42): seeded subsample in 03.1, recorded in `uns["subsample"]`.
- `preprocessing.bright_cells: remove | flag`: `flag` keeps all cells with `obs["bright_flag"]` (1/0); drop them
  in 04 with `clustering.exclude: {bright_flag: [1]}`. TopGut_PCF_analysis: `flag` (project/TopGut_mainrun).
- `mesmer_model_dir` in config.*.yaml (one model folder per machine); checked before any region is segmented.

Open:
- Set `mesmer_model_dir` in each project's `config.hpc.yaml` on the HPC (one shared copy of `Mesmer_model/` in
  work), then the project folders no longer need their own `models/`.
- TopGut tissue: decide the bright-cell workflow: cluster the flagged cells alone first, then exclude the noise.
- 04, marker dendrogram of the dotplot (`Z_markers`, correlation linkage on cluster means): would fail like the
  heatmap did if a marker is constant across clusters; same euclidean fallback if it happens.
- `tools/compare_runs.py` compares the 03 CSV and cluster labels, not `layers`, `X` or obs flags.

## PDO finding (phenalizer/pdo.py)

- **Membrane-style signal for the watershed.** The watershed signal is now the highest marker
  value per cell, ranked within the region, with cut-offs at the 20th and 60th percentiles of the
  smoothed image. Try building it like the segmentation membrane signal instead: per marker
  `[low percentile, high percentile, weight]`, clipped and weighted, then combined, e.g.

  ```yaml
  membrane:                 # channel: [low percentile, high percentile, weight]
    E-cadherin: [90, 99.7, 1.0]
    Pan-Cytokeratin: [85, 99.2, 1.0]
    CD147: [85, 99.5, 1.0]
    b-Catenin1: [85, 99.5, 1.0]
    Beta-actin: [90, 99.95, 0.2]
  global_threshold: [0.90, 0.999]
  ```

  and add markers that fill the cytosol and nuclei (e.g. DAPI), so organoid interiors are not
  holes in the signal image. Compare with the current signal on reg007, reg011, reg015, reg023.
- Dense regions (reg011, reg004) stay one large object with either method; check whether the
  membrane-style signal splits them.
- Dense regions: `split_by_lumen` (with `close_px`) splits touching ring-shaped organoids, but
  compact, spun-down masses and solid tissue cannot be told apart automatically (lumen area and
  cell density per area overlap). For now solid regions are listed in `pdo.solid_regions`.
  Future samples should be embedded less compactly so lumen splitting can work.
- Check the PDO outlines on the images (region TIFF, e.g. E-cadherin + DAPI) before trusting
  the splits; so far they were judged from cell positions only.
- **Lumen readout** (`pdo.lumen_readout`, done): mean of `pdo.lumen_markers` over each organoid's
  lumen, from the region TIFFs and the Mesmer masks (`pdo.export_masks`). Open points:
  - collapsed, slit-like lumens get no mask (narrower than the cell margin plus minimum size allow);
  - organoids whose walls are unassigned get no or partial lumens. Idea: find lumens directly in the
    cell mask image (holes surrounded by cells, independent of PDO assignment), then attach each lumen
    to the organoid around it, or use the lumens as seeds for splitting.
- **close_px per region.** 10 vs 15 px depends on packing: in dense regions 15 px gives more and
  smaller organoids (more lumens closed), in sparse regions it merges neighbouring rings. Idea:
  `close_px: [10, 15]`, and per region keep the largest value at which the organoid count does not
  drop and the largest organoid does not grow; record the chosen value in the summary.

## Background mask (phenalizer/background.py)

- Test on the multi-cancer TMA (many tissue types) and with Mesmer whole-cell masks; check the 4 µm margin.
- Read Mesmer masks from 02's `masks_<region>__<seg_model>.npz` (`segstate.load_masks`; now: .npy/.npz/.tif label masks only).
- Decide whether the real ITCAIM project gets the layer now (tested on a copy only).

## QuPath display ranges and colours

- Display ranges are per region (10th / 99.95th percentile of that region). Option planned: pool the
  percentiles over regions of the same tissue type (metadata column, e.g. lung punches vs spleen/bone-marrow
  controls in ITCAIM), so that regions of one tissue are comparable by eye. Not one range per slide: bright
  control tissue would make the others look dim.
- ITCAIM channel colours: lineage table `projects/ITCAIM/channel_colors.csv` (now tab20 in channel order);
  apply by re-conversion or by setting colours in `apply_display_ranges.groovy`.

## Membrane image for Mesmer (fix/membrane-combine, 2026-12-02)

- Fixed: the first region of every notebook batch (02.1 and 02.2) and the 02.1/02.2 test segmentation were
  segmented with the patch cell's combination (no global_threshold, scaled by the max), all later regions with
  the batch function's (with global_threshold). 02.2's batch call passed no membrane_config: from its second
  region on every channel got the fallback (50, 99.95, 1.0) and global_threshold 99.995. Now one recipe
  (`phenalizer/membrane.py`) for every step; see CLAUDE.md and docs/updates/2026-12-02_membrane_recipe.md.
- Results segmented before the fix: in every notebook 02 run the first region of the batch differs from what
  its preview showed (test_run: reg004; Pim_mainrun: the first region of each batch run). Not re-segmented;
  decide per project whether it matters (only that region; compare_runs.py --masks shows the size).
- Project copies of 02.2 (test_run, TopGut_Secondments_Pim, TopGut_PCF_analysis, KFO_project7) are local
  versions with hard-coded configs and are not synced (02.2 is not in sync_notebooks CONVERTED): with the new
  utils they stop with a TypeError (old arguments). Replace them by the master when one is needed again.
- feature/parallel-segmentation: done 2026-12-02 (main merged in, the runner takes `recipe=`, flag dropped).

## QuPath annotation trial (TMA5; tools/hpc/annotation_trial.sh)

- Trial folder on scratch (`annotation_trial/TMA5/download|upload`, purged after 13 days): copy every upload
  to work at once (`annotation_trial.sh copy-uploads TMA5`).
- Move the down/upload folders to cephfs-2 once the .temp files are gone there: change `TRIAL_BASE` in
  `tools/hpc/annotation_trial.conf` (the only place the paths are set).
- Metadata columns (2026-12-01; merged into main 2026-12-02, 5968508): tissue_type (TopGut: duodenum | tonsil | stomach),
  seg_model (was seg_category: the segmenter ID, round 1 mesmer_v1), region_type (data | control | excluded);
  dictionary in settings.yaml `metadata:`, checked by `phenalizer.metadata.validate`. Biological columns are
  added by the annotator (unchecked until they get an entry in the section). Open:
  * the segmenter reads seg_model per region (`metadata.seg_models`): done 2026-12-02 on feature/parallel-segmentation
    (phenalizer/segstate.py: per-region model, file names with the ID, records, up-to-date check; 02.2 = runner front
    end). Open: see "Segmentation" below;
  * trained models: one folder per model in projects/<name>/models/<ID>/ (next to Mesmer_model/; the folder
    name is the seg_model ID, `settings.seg_model_source`). What the folder must contain: segmentation chat;
  * round-1 version is `mesmer_v1` (renamed from v1, eda9334). project/TopGut_mainrun has main merged in
    (2026-12-02): its `projects/TopGut_PCF_analysis/settings.yaml` holds the segmentation + metadata sections,
    settings.draft.yaml is gone there; on main the draft stays until project/TopGut_mainrun is merged;
  * 04 does not call validate (stage clustering) yet: only the subset rule of 03.1/03.2 guards it.
- Live metadata.csv (2026-12-01, feature/metadata-live, on main; replaces the template of feature/metadata-flow;
  see CLAUDE.md). TopGut (run from the Phenalizer_topgut worktree, so its settings.yaml is used):
  `bash tools/hpc/annotation_trial.sh metadata` creates
  `TopGut_PCF_analysis/metadata.csv` (438 regions) + origin + regions sidecar, then delete the old
  `metadata_template.csv` (empty; its values would be taken over). Then TMA5 `prepare` again (worksheet
  `TMA5_metadata.csv`; the old empty `download/metadata_template.csv` is removed). Tell Adrian the names.
- metadata.csv by hand: not while 01 or copy-uploads runs (the write is refused if the file changed meanwhile;
  `metadata.csv.lock`). Renumbered slide (metadata_regions.csv stop): renumber the rows by hand from
  `extractor_v2_run/compare/<TMA>_compare_old_new.csv`, then fix metadata_regions.csv.
- TMA5 reg016, page 91 = **CD68** (TMA5's qptiff and the HPC channelnames.txt; the D: copy says CD117): one 512 px tile
  unreadable in the qptiff (tile 3247), zero in the crop. Cells there have CD68 = 0: drop or flag them in 03.1
  (region pixels x 1856-2368, y 2304-2816) before CD68 levels.

## Channel order differs between slides (found 2026-11-30, urgent)

- `tools/check_channel_order.py` (removed 2026-12-08) on the HPC (2026-11-30, all 10 TopGut qptiffs; differing pages in
  `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/channel_order_check.csv`): TMA3-TMA10 match the HPC
  channelnames.txt; **TMA1 (2nd run) and TMA2 differ in pages 62-95**: their Caveolin cycle (AF 750) was
  imaged earlier (page 62; page 95 on the other slides), so pages 62-94 hold the next marker of the list.
  The page filters confirm the qptiff names on every differing page. Pages 0-61 and 96-101 agree.
- There are two channelnames.txt: the HPC one (`qptiff/channelnames.txt` on cephfs-2) fits TMA3-10; the copy
  on D: (`D:\PCF\TOP-GUT\qptiff\channelnames.txt`) has the TMA1/TMA2 order.
- The pipeline names page k of every slide after line k of channelnames.txt. So: results made with the HPC
  file have 34 mislabelled markers in TMA1 and TMA2 (among them CD8, CD68, CD14, CD103, CD34, MUC2,
  Collagen IV); results made with the D: file have them in TMA3-10. Check which file each run used, and
  whether a membrane or tissue-finding channel lies in pages 62-95 (02.1, 01).
- Fix to decide: per-slide channel names (from each qptiff's <Biomarker>) in 02/03.1, or new crops of TMA1/TMA2
  with the pages in the common order (the existing crops stay as they are). One channelnames.txt per order, or
  none, instead of one file for all slides.
- OME-TIFFs: the trial uses each qptiff's names (`OME_NAMES=qptiff`); `region_to_ome.py --names check`
  (default) stops on a slide whose order differs from the channelnames.txt next to it.

## Per-slide channel names (phenalizer/channels.py)

- Done (main be330fc, 2026-12-01): notebook 00 writes `<slide>_channelnames.txt` per qptiff and stops on
  a different marker set; 01, 02.1 (and 02.2), 03.1, OME-TIFFs, the trial tooling read each region's slide file;
  03.1 aligns columns by name into the project order. test_run unchanged (its slide file = its channelnames.txt).
- To do: **`topgut/eosinophil`** (`phenalizer/eosinophil.py`, not on main): `MARKER_PAGES` hard-coded in the
  TMA1/TMA2 order (MPO 88, CD117 91). Right for TMA2 (the 2026-11-25 check), wrong for TMA3-10 (page 88 = H type 1,
  91 = CD68). Resolve the pages by name per slide before running it on any other TMA.
- To do: `feature/marker-separation` `tools/marker_separation.py --channels FILE` takes one name list for all regions:
  per-slide file per region before it is used on TopGut (report only, not changed).
- Checked 2026-12-01: `tools/audit_feature_order.py` on HPC work + scratch found 17 feature tables (all KFO_project7),
  0 mislabelled, no TopGut feature tables. If a TopGut 02 run turns up elsewhere: the old 02.1 configs used membrane
  channels in pages 62-95 (Caveolin, CD11b, CD11c, CD56; CD117 in 02.2), so TMA1/TMA2 masks from a run with the
  TMA3+ channelnames.txt (or the reverse) were made from other channels: segment again, not only rename.
- `utils.extract_channel_names_from_qptiff` (single file, dedupes, reads every page) is only used by notebook 00's
  optional single-file cell.

## Segmentation (02.1, 02.2, tools/segment_regions.py, phenalizer/segstate.py)

- seg_model contract (2026-12-02, feature/parallel-segmentation, not on main): see CLAUDE.md "Segmentation per
  region" and docs/updates/2026-12-02_seg_model_contract.md. Open:
  * new test_run reference: done 2026-12-02 (19 regions, new names, records; old one in
    test_run/old_results/2026-12-02_pre_membrane_fix/);
  * 03.1 checks every crop of the settings' slides; a subset run (only some regions) needs a crop folder with
    only those crops. A `regions` choice in 03.1 if needed;
  * the preview-all cell of 02.1/02.2 draws every region with the active recipe; regions with another seg_model
    get their own recipe only in the runner's per-region previews;
  * segmentation.slurm for TopGut: sinfo received 2026-12-02; values proposed after the HPC test_run check;
  * 02.2 synced (Matthias, 2026-12-02): only into test_run and TopGut_PCF_analysis (`ONLY_FOR`);
  * trained models (models/<ID>/; idea: MODEL.yaml with a sha256 of the weights, weights outside git): not now.
- Pickles: done 2026-12-02 (Matthias: yes, half-size overlay): masks npz + features csv + overlay npz (uint8,
  1/2) instead of the seg_output pickle (crop twice) and the float32 overlay pickle (~3.6 TB for TopGut).
- Masks folder (2026-12-16): `04_Mesmer_segmentation_results` is inside `02_segmentation/` in the HPC layout too.
  Existing HPC projects move `<old>/04_Mesmer_segmentation_results` into `02_segmentation/` when they switch (status
  shows "partial" otherwise).
- Overlapping crops (TMA8 027/028, TMA9 029/030, TMA10 022/023): cells in the overlap are segmented twice (see below).

## Tissue extractor v2 (notebook 01, phenalizer/extract.py)

- Done, merged into main 2026-11-27: tile-wise reader with per-tile error log, row numbering, region map
  and offsets from the extractor. Off by default; test_run unchanged.
- TopGut re-extraction: `projects/TopGut_PCF_analysis/settings.draft.yaml` -> settings.yaml with the 10 slide
  names and cutoffs; check region_map.png per TMA, then set `regions:` with the new numbers; then re-run 02 ff.
  ~1.8 TB (1.94 TB decimal) of region TIFFs for the 10 slides; staged on scratch, handed over to cephfs-2 (see below).
- TMA2 on the HPC: done, see "TopGut re-extraction" below (copy replaced, whole-file sha256 checked).
- `tools/check_region_map.py` (branch topgut/eosinophil) duplicates the region-map drawing; let it use
  phenalizer/extract.py once both branches are merged.


### TopGut re-extraction with extractor v2 (2026-11-26)
- Pass 1 (detection, `x2_detect.sbatch`, now `tools/hpc/detect_regions.sbatch <project>`): 10 slides, same
  region counts as the old run, rows OK.
  Peak memory 64G (the limit): `downscale_local_mean` makes a float64 copy of the full slide. Pass 2 asks 96G.
- Pass 2 (`x2_extract.sbatch TMA<n>`, now `tools/hpc/extract_regions.sbatch <project> TMA<n>`; one job per slide):
  regions "1-N" (fragments later), crops
  to scratch `/data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/extractor_v2/<TMA>/01_tissue_extract`
  (purged after 13 days!). cephfs-2 is full (14.8/15 TB): decide where the crops are stored before the purge.
- TMA2: wait for the new copy (old one renamed to ...qptiff.damaged); check sha256 18ae770b... first.
- Pass 2 done (2026-11-26), 9 slides, 1.6 TB on scratch. Checked against the old crops
  (`tools/hpc/x2_compare.sbatch`, matched by slide position; the 10 tiny crops whose old position was only
  estimated were matched by sha256): every old crop is reproduced byte for byte under its new number.
  Exceptions, as expected: TMA5 page 91 (old: all 0 in all 44 regions; new: real signal, only tile 3247 in
  reg016 zeroed) and TMA10 regions without an old crop (old run: 6 of 35).
  Old -> new numbers per slide: `extractor_v2_run/compare/<TMA>_compare_old_new.csv` (work).
- Still to do: the fragments (e.g. TMA4 4/5, TMA9 29/30). (TMA2, staging + verified handover: done, below.)
- Overlapping crops (region preview, padding 0, 2026-11-27): TMA8 027/028 (027 = haze artefact, no tissue),
  TMA9 029/030 (speck), TMA10 022/023 (broken-off piece of 022, real tissue). Kept separate on purpose (no
  merge: distances across the tear). But the overlapping stripe is in both crops, so its cells are segmented
  twice. To do (02/03): keep a cell only in the region whose watershed mask contains it (region offsets +
  the detection's region mask), or drop cells inside the other region's box.
- Handover (2026-11-27): crops stay on scratch (staging) until checked, then `x2_handover.sbatch TMA<n>` (now
  `tools/hpc/handover_regions.sbatch <project> TMA<n>`) copies them to `qptiff/01_tissue_extract` (cephfs-2) with
  sha256 per file. The old crops of a slide
  must be removed there first (same names, old numbering; cephfs-2 is full anyway): the user's decision.
- TMA2 (2026-11-27): new copy from D: on the HPC, the damaged one renamed to `...qptiff.damaged`. sha256 of the
  WHOLE file = the D: copy (18ae770b5c44e9723a3c3515b60c35879f3dbfad6cf64ef69128c5abcfd0807b; damaged copy
  44eccfe2...), so page 4 tile 5455 is byte for byte the D: version, which decodes. (That tile lies outside
  every region, so the extraction never read it; no direct decode test on the HPC.)
  `x2_extract TMA2`: 46 region TIFFs, 197G, no corrupt tiles. `x2_compare TMA2 --old-padding 1` (old crops: WSL
  run, padding 1): 45 of 46 identical. The exception was a fault in the OLD crop: reg009 page 18, row 835,
  columns 1727-4094 (2368 px, slide tiles 1420-1425) all 0 in the old crop; the source qptiff (read with plain
  tifffile) has real values there (69-95) and equals the new crop exactly. The old reader lost part of a row
  without any message; the tile reader would have logged it. Old TMA2 crops deleted afterwards.
- Old crops: all 409 removed from `qptiff/01_tissue_extract` (the 6 small files kept). Old -> new numbers of
  all 10 slides: `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/extractor_v2_run/compare/`.
- Handover DONE (2026-12-01): all 10 slides in `qptiff/01_tissue_extract` (cephfs-2), each with its manifest
  `<slide>_handover.csv` (file, bytes, sha256). Files per slide (crops + region map + offsets; TMA2 also the
  preview png/csv, TMA5 also the corrupt-tile log): TMA1 44, TMA2 50, TMA3 48, TMA4 46, TMA5 47, TMA6 43,
  TMA7 48, TMA8 49, TMA9 49, TMA10 37. Copy jobs 32227329-32227338 and staging-delete jobs (`--delete-staging`,
  re-verifies sha256 first) 32522067-32522076, all exit 0. Re-checked 2026-12-01 against the manifests (every
  file present, size matches). Scratch `extractor_v2/` removed. Executed notebooks of pass 2:
  `extractor_v2_run/extract_notebooks/` (work). ~1.94 TB used of the quota; handover_crops.py checks
  file-system free space, not the CephFS quota: check `getfattr -n ceph.quota.max_bytes` / `ceph.dir.rbytes`
  on the project dir by hand before a big copy.
- HPC region jobs for any project (2026-12-09): x2_extract/x2_handover/x2_detect renamed to
  `tools/hpc/extract_regions.sbatch <project> <tag>`, `handover_regions.sbatch <project> <tag> [--dry-run|--delete-staging]
  [--staging DIR]`, `detect_regions.sbatch <project>`; paths from `projects/<project>/config.hpc.yaml`. One pickup
  folder shared with notebook 01: `extract_stage_path` if set, else `<scratch_path>/01_tissue_extract_staging/`
  (only with the old key `scratch_path`; its new name is `results_path`, which needs `extract_stage_path`);
  run files in `<results_path>/01_extract_runs/<tag>/`. `x2_compare.sbatch` is left as it was (old crops are gone).
- Handover `--remove-stale` (2026-12-09): deletes the slide's files in the final folder that are not in the pickup
  folder (old crops, e.g. TMA6 reg021 after the new spec left region 21 out), after every copy is verified; with
  `--dry-run` listed as "would remove". Without it they are kept and listed, as before.
- Region previews: TMA2's was written by its extraction (code e778772) and is in `qptiff/01_tissue_extract`. The
  other 9 slides were extracted before the preview existed: their previews are only in
  `extractor_v2_run/01_tissue_extract/` (detect run, work) and on D: `extractor_v2_test/previews/`.

## Metadata (phenalizer/metadata.py, 03.2_update_metadata)

Done 2026-11-26: metadata can be re-mapped into an existing AnnData without rerunning 03.1
(notebook 03.2 or `tools/remap_metadata.py`), logged in `uns["metadata_remap"]`. Open points:

- **04 does not check empty subset values itself.** `clustering.subset` compares values as text,
  so an empty value becomes "nan" and the cells drop out silently. 03.1 and 03.2 now stop in that
  case, but a file from before 2026-11-26 or an edited AnnData can still reach 04 that way.
  Idea: call `check_empty_values` at the start of 04 as well.
- **Derived tables are not re-mapped.** A label change on a clustered/PDO file updates obs and
  `uns["PDO_table"]`, but CSVs and plots already written by 04, PDO finding or the project
  notebooks (e.g. glyco_by_condition) keep the old labels: run those again.
- Files made before 2026-11-24 have no `uns["metadata_columns"]`: the diff then cannot tell
  which columns were removed from metadata.csv.
- Pim_mainrun: `metadata_20261126.csv` fills tissue_type (PDO) for TMA2 reg022 and TMA3 reg019,
  so 04 (and PDO finding) must run again from the re-mapped 03.1 output. Checked in a scratch run
  (2026-11-26): the 34 added cells change the z-score over all PDO cells and the SOM, so flowSOM_1.5
  agrees in only 1899 and the metaclusters in 10811 of 78483 cells; MC numbers are permuted (e.g. old
  MC03 -> new MC09 in 20877 cells). Any MC annotation and the glyco/marker tables must be redone. Also check with Pim
  whether sample_origin "Thyroid" was removed on purpose for TMA3 reg001 and TMA4 reg003
  (TMA1 reg002 keeps it).
