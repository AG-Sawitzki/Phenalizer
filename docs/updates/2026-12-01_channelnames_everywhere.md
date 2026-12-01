# Update 2026-12-01: channel names per slide everywhere, on main

> **Superseded (2026-12-01, feature/metadata-live):** `metadata_template.csv` is no longer used. Notebook 01
> creates the live `root_path/metadata.csv` itself (`tissue_extraction.metadata_csv`); the annotator's sheet is
> `download/<TMA>_metadata.csv`, uploaded as `upload/<TMA>_metadata.csv`. See CLAUDE.md, "Live metadata.csv".

For: the master planning session. Follows `2026-11-30_per_slide_channelnames.md` and `2026-11-30_channel_order.md`.

## 1. State

* **main (local, 9 commits ahead of origin; Matthias pushes):** merge commit be330fc, then this note. All with `--no-ff`, it merges:
  * feature/per-slide-channelnames;
  * feature/annotation-trial-tma5 (8e99d3b, already pushed);
  * feature/channelnames-everywhere (head 6d56f96, pushed).
* 124 unit tests pass on main.
* HPC: worktree `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer_ch` = feature/channelnames-everywhere
  6d56f96. The main HPC clone stays on `project/Pim_mainrun`, which has uncommitted Pim notebook results; don't
  check out anything there.

**Rule now:** the per-slide `<slide>_channelnames.txt`, written by notebook 00 next to each qptiff, is the only
source of channel names. Line k is the `<Biomarker>` of full-resolution page k of that slide. No notebook or tool
reads the single `channelnames.txt` any more.

Background (confirmed by Adrian 2026-11-30): after TMA2, Caveolin was moved to the end of the panel. So pages 62-95
come in two orders:
* order B = TMA1 (2nd run) and TMA2;
* order A = TMA3-10.

Both orders have the same 102 markers.

## 2. What changed (feature/channelnames-everywhere)

| Commit | Content |
|---|---|
| d42d7e3 | `phenalizer/channels.py`: region → slide → its file (`region_channels`, `region_channels_file`); `check_marker_sets` (stops, naming the slide and the marker, if the marker sets differ); `project_order` (the order of most slides; on a tie, the slide that sorts first); `align_channel_columns` (by name) |
| 05fce92 | Notebooks 01 (overview pages per file), 02.1 and 02.2 (SPACEc `channel_file` = the region's own slide file, so the feature columns carry that slide's names), and 03.1 (checks every table, aligns columns by name into the project order, writes `03_preprocessing/channel_order.csv` and `adata.uns["channel_order"]`). `pdo.lumen_readout(channels_dir=)` |
| 2057c2f | Notebook 00: the long cross-check cell is removed. It writes all per-slide files, runs the marker-set check (stops on a different set) and reports the orders. The manual single-file cell stays, marked as no longer read |
| a8688ff | OME converter: names come from the slide file, which must equal the qptiff (`--names check`). New `tools/check_ome_channels.py` checks sidecars against the slide file |
| 4d20097 | Metadata template: the columns to fill are only `tissue_type`, `seg_category` (renamed `seg_model` later on 2026-12-01, see 2026-12-01_metadata_columns.md), `region_type` (`data` or `control`). `make_metadata_template.py --check FILE` checks a filled file. The how-to is updated |
| b5bbdae | `tools/audit_feature_order.py`: for each run and slide, reports whether the feature table columns are in that slide's page order. Reads headers only |
| 6d56f96 | CLAUDE.md, TODO |

## 3. Checks

| Check | Result |
|---|---|
| 5a unit test: two slides, different page orders | same values per marker name; a missing marker stops; one slide is unchanged |
| 5b test_run 01 / 02.1 / 03.1 / 04, main 8e99d3b vs branch (`compare_runs.py`) | **RESULT: IDENTICAL** (20/20 feature tables, 56,996 cells, max diff 0.0, both cluster labellings equal). Only change: `uns["channel_order"]` |
| 5c real TMA2 and TMA5 crop: Caveolin, CD161, CD8, CD68, CD117, MPO | feature = mean of its own page (≤ 5e-13). With the old single file, TMA2 "Caveolin" was OLFM4 and "MPO" was CD56 |
| 5d sidecars | TMA5 trial on the HPC: **44/44 OK**. Local: TMA2 reg014/021, TMA5 reg016, Pim reg011/012 OK |
| 6 audit of HPC work + scratch | 17 feature tables, all KFO_project7 (no channel file, so not TopGut): **0 mislabelled, no TopGut feature tables exist on the HPC** |
| 8 metadata template | `TopGut_PCF_analysis/metadata_template.csv` regenerated: 438 regions of 10 slides (TMA1 42, TMA2 46, TMA3 46, TMA4 44, TMA5 44, TMA6 41, TMA7 46, TMA8 47, TMA9 47, TMA10 35). The TMA5 trial copy already has the new columns (44 rows, empty) |

## 4. Audit of earlier results (report only, not changed)

* **Eosinophil scan** (`phenalizer/eosinophil.py`, branch topgut/eosinophil, not on main): `MARKER_PAGES` is
  hard-coded in order B (MPO 88, CD117 91).
  * This is right for TMA2, so the 2026-11-25 check stands.
  * It is wrong for TMA3-10: page 88 is H type 1 and page 91 is CD68.
  * Before running it on any other TMA, resolve the pages by name per slide.
* **Marker separation** (`tools/marker_separation.py --channels FILE`, feature/marker-separation): takes one name
  list for all regions. It needs the per-slide file per region before it is used on TopGut.
* **Old TopGut 02.1/02.2 membrane setups** (Caveolin, CD11b, CD11c, CD56; CD117) all lie in pages 62-95.
  * Masks made with the wrong single file are made from other channels, so those slides need segmenting again, not
    only renaming.
  * The audit found no such TopGut outputs on the HPC. If one turns up elsewhere, run the audit on it.
* **Pim** (5 slides, one order): not affected.

## 5. TMA5 annotation trial

* The images are verified: names match their slide (44/44), and there is 1 known damaged tile (reg016 CD68, listed
  in README.txt).
* Adrian is annotating.
* If he downloaded `metadata_template.csv` before 2026-12-01, he should take the current one (new columns).
* The scratch folder is purged from about 2026-12-13. After his upload, run `annotation_trial.sh copy-uploads TMA5`.

## 6. Next steps to plan

1. Push main (`cd ~/GitHub/Phenalizer && git push origin main`).
2. HPC: the HPC clone stays on `project/Pim_mainrun`. Bring main's changes into the project branch (merge main into
   project/Pim_mainrun, after its notebook results are committed or saved), or run TopGut from a main worktree.
   Then the `Phenalizer_ch` worktree can be removed (`git worktree remove`).
3. TopGut 01 → 02.1 → 03.1 on all 10 TMAs with main: the first full run with per-slide names. In 03.1, check
   `channel_order.csv`: expect TMA1 and TMA2 = order B, `same_order_as_project` False.
4. Eosinophil scan: pages by name per slide (before it is used on TMA3-10). Marker separation: per-slide file.
5. Annotation import (`phenalizer/annotations.py`) on Adrian's first TMA5 upload.
6. Open from earlier:
   * the del_TMA1..10 cleanup jobs (32522067-76): check COMPLETED 0:0 and staging empty;
   * `feature/pre-topgut-fixes` (test_run check stopped) and `check/pre-topgut-merge` (local throwaway);
   * the Pim_mainrun 04 and PDO finding rerun after the 2026-11-26 metadata re-map;
   * ITCAIM conf for Juliette (HPC paths, v2 crops, `projects/ITCAIM/channel_colors.csv`).
7. Local leftovers that can be deleted:
   * `~/phenalizer_runs/2026-11-30_channels_check/` and `2026-11-30_pretopgut_check/` (about 33 GB);
   * `qupath_test/trial_TMA5/`;
   * the per-slide files copied into `D:\PCF\TOP-GUT\qptiff\`;
   * the untracked `projects/test_run/models` symlink in the local `Phenalizer_ch` worktree;
   * the local worktree and branch once it is pushed (it is fully in main).
