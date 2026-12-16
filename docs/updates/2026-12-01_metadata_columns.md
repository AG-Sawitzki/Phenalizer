# 2026-12-01 Metadata columns: seg_model, the settings dictionary, validate

Branch `feature/metadata-columns` (from main 4b8f260). Decisions: Matthias, 2026-12-01.
Merged into main 2026-12-02 (5968508; 169 tests OK, test_run 03.1 + 04 before/after the merge: RESULT: IDENTICAL).

## 1. What is decided

* 01 maintains `root_path/metadata.csv` (no template file; `tissue_extraction.metadata_csv`, off by default, on
  for TopGut). Columns written by 01: `qptiff_file, region, unique_region` (help only), `tissue_type`,
  `seg_model`, `region_type`.
* `seg_model` replaces `seg_category`. It is the segmenter ID to use for that region. 01 writes the project's
  round-1 ID into every row (a segmentation version name, e.g. `mesmer_v1`, never "default"). A trained model's
  ID (e.g. `seg_epith_v001`) is written there later, by hand or by an upload.
* What actually segmented each cell goes to `obs["seg_model_used"]`, from the segmentation records.
  03.1 and 03.2 list the regions where `seg_model != seg_model_used` ("re-segment these").
* `region_type`: `data | control | excluded`. `tissue_type` (TopGut): `duodenum | tonsil | stomach`.

## 2. The settings section

```yaml
metadata:
  tissue_type:
    description: tissue of the punch
    read_by: [04 clustering.subset / exclude, plots and tables by tissue]
    required_before: clustering            # segmentation_round2 | preprocessing | clustering
    allowed: [duodenum, tonsil, stomach]   # or free_text: true
    example: duodenum
  seg_model:                               # no allowed list: the segmentation versions + the model folders in models/
    required_before: segmentation_round2
    new_rows: mesmer_v1                    # default: segmentation.active
  region_type:
    allowed: [data, control, excluded]
```

No section means no checks: behaviour as before (test_run, Pim_mainrun, KFO, ITCAIM). The settings load
stops on unknown keys, a missing allowed/free_text, an example or new_rows outside the list, seg_model with a
list, `new_rows: default`, seg_model without segmentation versions, and clustering.subset/exclude values that
are not allowed values of a listed column. TopGut: filled in `projects/TopGut_PCF_analysis/settings.draft.yaml`,
together with a `segmentation:` section (round 1 as `mesmer_v1`, the membrane set of `v1` on project/TopGut_mainrun).

## 3. validate and where it is called

`phenalizer.metadata.validate(df, settings, stage=None, partial=False)` stops (MetadataError) and names region,
column, value and the nearest allowed value:

* a non-empty value outside the allowed list: exact match, case and spaces count (`'Duodenum' -> did you mean
  'duodenum'?`, `' stomach' -> 'stomach'`); free-text columns pass;
* seg_model missing or empty; a seg_model that is neither a segmentation version nor a model folder;
* `stage`: columns whose required_before is that stage or earlier must be filled; at preprocessing/clustering
  also every clustering.subset column (missing or empty somewhere);
* `partial` (an upload): values only, since an empty cell never changes the master.

| Caller | Stage | Effect |
|---|---|---|
| `make_metadata_template.py --check FILE --settings S` (`--partial` for a worksheet) | none | exit 1, listed |
| `annotation_trial.sh copy-uploads` -> `metadata_sheet.py merge --settings` | partial | not merged |
| 01 (`update_master(..., settings=)`) | none | warnings only (01 does not stop on a hand-typed value) |
| 03.1 (`check_metadata_03`, after map_metadata) | preprocessing | stops |
| 03.2 (`preview_remap`: stop list; `remap_metadata`: raises) | preprocessing | stops |
| segmenter's model selection (`metadata.seg_models(meta, settings, regions)`) | segmentation_round2 | stops |

`read_metadata` keeps the managed columns when they are empty everywhere (since feature/metadata-live), and a
clustering.subset column that is missing or all empty stops 03.1/03.2 (`check_empty_values`, as before).

## 4. Files next to metadata.csv and in the download folder

* `metadata_columns.txt`: the section as text (what, allowed, example, written by 01, needed before, read by),
  written by 01 / `metadata_sheet.py master --settings` when it changed.
* `prepare` copies it into `download/README.txt` (section METADATA COLUMNS) beside `<TMA>_metadata.csv`; step 4
  of README.txt points to it.

## 5. seg_category -> seg_model

| Place | Change |
|---|---|
| `phenalizer/metadata.py` | `MANAGED_COLUMNS = ("tissue_type", "seg_model", "region_type")`; `SEG_MODEL`, `SEG_MODEL_USED` |
| `phenalizer/metadata_sheet.py` | `DEFAULT_COLUMNS` from it; `LEGACY_COLUMNS = {"seg_category": "seg_model"}`: an empty old column is dropped (01: report action `removed_column`; worksheet; upload), one with values stops; `ALLOWED` region_type + `excluded` |
| notebook 01, last cell (+ synced copies) | markdown text; `update_master(..., settings=settings)` |
| `tools/hpc/annotation_trial.sh` | `--settings` for metadata and copy-uploads (`$SETTINGS`, else settings.yaml, else settings.draft.yaml) |
| `tools/make_metadata_template.py` | docstring; `--check` reports a seg_category with values; `--settings`, `--partial` |
| `tools/prepare_annotation_trial.py` | README step 4 (seg_model, excluded, METADATA COLUMNS) |
| `docs/qupath_annotation_howto.md` | the column table (TopGut values), exact spelling, old seg_category column |
| CLAUDE.md, docs/TODO.md | text |
| update notes 2026-11-30 (per-slide channelnames), 2026-12-01 (channelnames everywhere) | a note that seg_category became seg_model |
| tests | `test_metadata_template.py` (column list), `test_metadata_columns.py` (new) |

## 6. Segmentation plan: what differs now ("model selection")

For the segmentation chat to update its plan:

1. **model_by -> seg_model.** There is no `model_by` map in settings. The segmenter takes each region's model
   from metadata.csv: `phenalizer.metadata.seg_models(root_path/metadata.csv, settings, regions)` returns
   `{unique_region: seg_model}` after validating (every region has a row, no empty seg_model, every ID a
   segmentation version or model folder). A different model for some regions = a different seg_model in their
   rows (by hand, or through an upload), not a settings change.
2. **IDs = versions + model folders (decided 2026-12-01).** There is no separate registry. A seg_model value is
   either a segmentation version of settings.yaml (`mesmer_v1`: Mesmer with that version's membrane settings) or
   the name of a folder in the project's `models/` (`projects/<name>/models/seg_epith_v001/`, the same folder
   that holds `Mesmer_model/`; the folder name is the ID). `Mesmer_model` itself and names starting with `.` or
   `_` are not IDs; a folder with a version's name stops the settings load. `settings.seg_model_ids()` lists them,
   `settings.seg_model_source(id)` says how to run one: `("version", name)` or `("model", folder)`. What a model
   folder must contain (weights, a note of what it was trained on) is for the segmentation chat to fix.
   Note: feature/pre-topgut-fixes (not on main) adds the config key `mesmer_model_dir`; if it is merged, the
   model folders should be read from there too.
3. **Provenance.** `obs["seg_model_used"]` comes from the per-region record
   `segmentation_dir_02/_runner/<unique_region>.done.json` (`segmentation_version`, written by
   tools/segment_regions.py), else from the folder's single `segmentation_<version>.yaml`. The runner must write
   the ID it actually used (for a trained model: its seg_model ID) into that field.
4. **Several models in one segmentation folder.** `segment_regions.py region_state` stops when a region was done
   with another version than `segmentation.active`, and the docs say "results of two versions are never mixed"
   in one folder. With per-region seg_model one folder holds several models: the runner has to compare a region's
   record with that region's seg_model (not with `active`), and re-segment or skip accordingly. The folder-level
   `segmentation_<version>.yaml` then no longer describes every region: per-region records are required (with
   several versions' records and no per-region one, seg_model_used is empty = unknown).
5. **Round 2.** `required_before: segmentation_round2` on seg_model: `seg_models` validates at that stage.
   03.1/03.2's "re-segment these" list (seg_model != seg_model_used) is the to-do list of round 2.
6. **Naming.** The round-1 version is `mesmer_v1` in the TopGut draft and (renamed from `v1` on 2026-12-01,
   eda9334; nothing was segmented with v1) in settings.yaml on project/TopGut_mainrun.

## 7. Checks (WSL, 2026-12-01)

| Check | Result |
|---|---|
| unittest (all tests; 23 new in tests/test_metadata_columns.py) | 168 tests OK |
| tools/test_metadata.py | ALL OK |
| sync_notebooks.py --check | all copies equal the masters |
| test_run 01 (region 11 only, test_run settings unchanged) | reg011 byte-identical to test_run; metadata cell: "not written here" |
| test_run 02 | not run: no 02 code or notebook changed |
| test_run 03.1 + 04 (frozen 02 outputs, test_run settings.yaml) | compare_runs RESULT: IDENTICAL (03 table max abs diff 0.0; flowSOM_1.5 and _meta10 labels 5105/5105). "same row names: False" is the known integer index of the 2026-11-12 table |
| TopGut migration simulation (master made by 4b8f260 with empty seg_category, then `metadata_sheet.py master --settings settings.draft.yaml`) | seg_category dropped, seg_model = mesmer_v1 in every row in its place, metadata_columns.txt, backup + report; `--check --settings`: fine; second run: unchanged |
