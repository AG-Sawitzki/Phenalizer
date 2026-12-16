# Update 2026-11-30 (evening): per-slide channel names, TMA5 trial done, next steps

> **Superseded (2026-12-01, feature/metadata-live):** `metadata_template.csv` is no longer used. Notebook 01
> creates the live `root_path/metadata.csv` itself (`tissue_extraction.metadata_csv`); the annotator's sheet is
> `download/<TMA>_metadata.csv`, uploaded as `upload/<TMA>_metadata.csv`. See CLAUDE.md, "Live metadata.csv".

For: the master planning session. Follows `2026-11-30_channel_order.md` (branch feature/annotation-trial-tma5).

## 1. Per-slide channel names: done for notebook 00, on GitHub, not on main

Branch **`feature/per-slide-channelnames`** (from main b730365, pushed; 3 commits):

| Commit | Content |
|---|---|
| ed90010 | `phenalizer/channels.py`: `<slide>_channelnames.txt` per qptiff, written next to it. Line k = `<Biomarker>` of full-resolution page k (`<ImageType>FullResolution`), i.e. page k of that slide's region TIFFs. No dedupe; duplicate or missing names stop. `write_all_slide_channelnames()` writes all of them and returns a summary: slides grouped by page order (A = order of most slides, B, ...), same marker set, same as the single channelnames.txt, first differing page. A changed file is kept as `.before_<date-time>`. `tools/write_slide_channelnames.py` does the same without a config file. 6 tests. |
| f7bc716 | Notebook 00: a new cell after the presence table writes the N files and warns if the orders differ. The old cells (single channelnames.txt) are unchanged. 00 is now in `tools/sync_notebooks.py`; copies are synced to test_run and TopGut_Secondments_Pim. |
| fb1fde9 | CLAUDE.md (channel order is per slide), TODO (what is left). |

**On the HPC (2026-11-30): the 10 files are written** in `/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff/`:
order B = TMA1 (2nd run), TMA2; order A = TMA3-TMA10 (= the HPC channelnames.txt). Same 102 markers on all slides.
This agrees with `tools/check_channel_order.py` (on the trial branch).

Why it was missed before: notebook 00's presence check compares *sets* of names ("present in ALL files
(102)"), not their order. Its "all identical" step did not write a file because the orders differ. The
single channelnames.txt was then written by hand from one slide: TMA3+ on the HPC, TMA2 on D:.

**Still to do:** the consumers still read the single channelnames.txt, so TMA1/TMA2 stay mislabelled
(pages 62-95) until they change. Proposal from the earlier note:
* 01 (tissue overview: name -> page per slide);
* 02.1 (`membrane_channel_setup`; SPACEc `channel_file` = the region's own slide file, so the feature columns carry the right names);
* 03.1 (match marker columns by name, one common column order, stop if a slide's marker set differs);
* `utils.extract_channel_names_from_qptiff` (dedupes, reads every page): keep it only for the single file, or replace it by `channels.page_channel_names`;
* existing TopGut results: find which channelnames.txt each run used (Caveolin before CD161 in a features.csv = the D: order), then rename the TMA1/TMA2 columns or rerun 02 for those two slides;
* verification: test_run identical (one slide, its file = channelnames.txt), plus TMA2 feature columns = its qptiff names.

## 2. TMA5 annotation trial: images ready, Matthias is downloading and testing

Branch **`feature/annotation-trial-tma5`** (pushed up to 1ca917f; c61fcdc local, push pending).

* **HPC run (2026-11-30):** `annotation_trial.sh` metadata / prepare / estimate / submit / results.
  * The metadata template has 438 regions of 10 slides (`TopGut_PCF_analysis/metadata_template.csv`).
  * TMA5: 44 regions, a crop for each; map, offsets and crops are in the handover manifest.
  * SLURM array 32525688: **44/44 ok, 44/44 verified, with display ranges, 145.5 GiB** (crops 206.5 GiB, ratio 0.70).
* **Folder:** `/data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/annotation_trial/TMA5/{download,upload}/`, on scratch, **purged from about 2026-12-13**.
* **Damaged tile:** reg016, page 91 = **CD68**, region px x 1856-2368, y 2304-2816. Values are 0 (a black square in that channel only). It is listed in README.txt.
* **README.txt now has a WHAT TO DO section** for the annotator (c61fcdc; on the HPC: pull, then `annotation_trial.sh prepare TMA5` rewrites it). The steps:
  1. copy to a local SSD;
  2. `create_projects.groovy` with IMAGES_DIR / PROJECTS_DIR / CLASSES_FILE (display ranges are set there; `apply_display_ranges` is not needed);
  3. annotate;
  4. fill `metadata_TMA5.csv`;
  5. `export_annotations.groovy` with Run;
  6. zip the project;
  7. upload;
  8. tell us, and we run `copy-uploads` to `annotations/qupath_v1/TMA5/`.
* **The tooling also fits ITCAIM (Juliette):** PROJECT / ANNOTATOR / paths in a copy of `tools/hpc/annotation_trial.conf`; any slide tag (`_<tag>_` in the slide name); classes from `projects/ITCAIM/qupath_classes.csv`. It was tested on an ITCAIM-like placeholder. Missing: the ITCAIM paths on the HPC, its v2 crops with region map and offsets, and a `projects/ITCAIM/channel_colors.csv` (channels are white until there is one).

## 3. Next steps to plan

1. **Merges.** Both branches add tools and docs only; no pipeline module output changes. `ome_convert.sbatch` defaults are unchanged.
   * feature/per-slide-channelnames: new module, notebook 00 cell, sync list.
   * feature/annotation-trial-tma5: metadata template, check_channel_order, trial tooling, how-to.
   * A test_run check is not needed for either (the 02-04 code is untouched). The notebook 00 copy in test_run changed, but 00 is not part of the comparison.
2. **Channel consumers** 01 / 02.1 / 03.1 per slide (section 1): its own branch, with the full test_run check.
3. **Existing TopGut results:** which channelnames.txt was used per run, then fix TMA1/TMA2.
4. **Metadata columns:** the final list (template proposal: tissue_type, patient_id, condition, seg_category, notes). Decided 2026-12-01: tissue_type, seg_model (replaces seg_category), region_type; see 2026-12-01_metadata_columns.md.
5. **ITCAIM:** HPC paths, extraction state (v2 with region_map), colour table, then a conf for Juliette.
6. **Trial folder to cephfs-2** once the .temp files are gone: `TRIAL_BASE` in the conf (one line).
7. **Open from earlier:**
   * the `del_TMA1..10` staging-cleanup jobs (32522067-76): check COMPLETED, 0:0, staging empty;
   * `feature/pre-topgut-fixes`: test_run check stopped on request (throwaway merge `check/pre-topgut-merge`, local);
   * local test leftovers: about 33 GB `~/phenalizer_runs/2026-11-30_pretopgut_check/`, 4 GB `qupath_test/trial_TMA5/`, scratchpad crops.
8. **Annotation import** (`phenalizer/annotations.py`, already on main) on Adrian's first TMA5 upload: GeoJSON -> obs columns. TMA5 has the HPC channel order, so its features are unaffected by the channel problem.
