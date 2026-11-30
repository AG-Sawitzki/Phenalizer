# Handover: background mask, annotation layers and hops (home PC, 2026-11-26 to 2026-11-29)

For the master chat planning clustering strategies with the QuPath masks as a guide.
Branch `feature/background-mask` (from `feature/annotation-import`), last commit see `git log`; transported as
`~/weekend_annotation_import/annotation_import.bundle` (no push). Details: `docs/updates/2026-11-27_annotation_import.md`,
`2026-11-27_qupath_regions.md`, `2026-11-28_background_mask.md`.

## What exists now

| Piece | Code | Output |
|---|---|---|
| QuPath annotations -> cells | `phenalizer/annotations.py`, `tools/import_annotations.py` | h5ad copy with `ann_*` obs columns, `uns["annotations"]`, CSVs, QC PNGs |
| Classes per project | `projects/<name>/qupath_classes.csv` (layer, label, colour, area/line, `cut_graph`, row order = overlap rule) | ITCAIM file has lung classes + `background,auto` |
| Hop distances | `phenalizer/hops.py`, `tools/compute_hops.py` | `hops_to_<target>`, `dist_to_<target>_px`, type-pair table, edge CSV, QC PNGs |
| Background mask (glass/air) | `phenalizer/background.py`, `tools/background_mask.py` | `<unique_region>.background.geojson/.json/.png` |
| QuPath import of computed objects | `tools/qupath/import_objects.groovy` | replaces only the imported classes, hand annotations untouched |

No SPACEc/TF needed for any of it. Tests: `python -m unittest tests.test_annotations tests.test_hops tests.test_background` (all pass).

## Per-cell columns usable for clustering (obs)
- `ann_architecture`, `ann_lymphoid`, ... one column per area layer of the class scheme (label of the area the
  centroid lies in; overlap order = row order of `qupath_classes.csv`). With the ITCAIM scheme also `ann_background`
  (should be empty: the mask stays > 4 µm from cell pixels).
- `ann_integrity_piece` (tissue piece after splitting along tear lines; no tear = one piece), `ann_integrity_tear`,
  `ann_tear_distance_px` (distance to the nearest tear line), `ann_integrity_other`.
- `ann_exclude`, `ann_exclude_reason` (cells in `exclude` areas; they leave the hop graph, hops -2).
- From compute_hops: `hops_to_lining` (-1 unreachable, -2 excluded), `dist_to_lining_px` (Euclidean, only within a piece).
- `clustering.subset` / `clustering.exclude` in settings.yaml select by obs values, so these columns can drive
  subsets directly (e.g. cluster only `ann_exclude == False`, or per architecture compartment), followed by the
  normalisation step of 04 (re-normalise after every removal of cells).

Ideas for the clustering tests (not done):
- Compartment-wise clustering (subset by `ann_architecture`) vs global; compare cluster enrichment per compartment.
- Masks as a check of clusters: a cluster that is spread evenly over all compartments, or concentrated at tear lines
  (`ann_tear_distance_px` small) or at the tissue edge, is suspect (edge/shear artefact, spill-over).
- A per-cell "distance to background" (tissue edge, glass) is not a column yet; easy to add from the mask (edge cells
  are often cut or bright). Ask for it if the clustering plan needs it.

## Background mask: method and decisions
- Crop downsampled 2x (~1 µm px). Per channel Gaussian 1 µm, robust z against the glass reference (pixels > 40 µm from
  any cell pixel: median, 1.4826 MAD). Score = **max over channels**: background only if *every* channel is at glass level.
- Threshold = glass-score median + **6 MAD** (user's choice; median-based on purpose, no means, no quantiles: q99 jumped
  to tissue level where anucleate tissue such as red cells sits in the glass reference).
- Kept > 4 µm from cell-mask pixels, opening 2 µm, pieces >= 25 µm². Conservative by design: lumens with protein
  (PDO lumen, villi/crypts, mucus, gastric glands) stay tissue.
- **Hierarchy: background is the lowest layer** (`hops.SUBORDINATE_LAYERS`). In the hop graph it cuts an edge only
  outside every other drawn area and never an edge that crosses a tear line (torn dim tissue must not cut the graph:
  the hop measure is meant to be tear-independent). Applied at hop time, not baked into the QuPath layer, so hand
  corrections survive; `background_mask.py --annotations` previews the effective mask.

## Results
- ITCAIM test slide (18 punches: lung reg001-012, marrow/spleen reg013-018; rough DAPI segmentation): threshold z
  6.6-10.8; 92-99 % of the glass reference called background; **0 of 876,827 short edges (< 15 µm) cut**. Layer imported
  into the real project (backup `D:\weekend\backup_itcaim_before_background_20261128_2237`), export v5 unchanged otherwise.
  Hops to lining: median 12 -> 14, max 54 -> 107 (paths follow alveolar walls instead of jumping across air).
- TopGut reg011 (Pim TMA1, Mesmer masks, 32 channels): crypt lumens and mucus stay tissue; 0 of 11,072 short edges cut.
- Multi-cancer TMA (17 channels, 36 cores, read from D:): threshold z 6.6-13.7; inside tissue mostly <= 0.02 mm²
  background; gland lumens, clefts and closed tears stay tissue; larger only in real holes (open tear reg023, lace reg015).
  Data on `D:\weekend\multicancer` (crops, rough cells, masks); montage `C:\weekend\qc\multicancer_background_montage.png`.
  Masks not yet in QuPath.
- PDO cores: **not tested** (not on the home PC).

## Known issues / user decisions pending
- **Tear lines at the tissue edge**: the background never cuts an edge crossing a tear line, but where a tear opens
  onto the glass the edges beyond the drawn end of the line can still be cut by the glass background. Current
  workaround: draw the tear line well out into the glass. Option: extend tear ends automatically until they leave
  the tissue (proposed, not built).
- ITCAIM reg004: `bronchus` polygon contains a 0.22 mm² air lumen, no `airway` drawn -> the graph crosses it.
- ITCAIM reg013/014/015/018: `lymphoid` polygons include 0.7-1.9 mm² of glass (drawn areas override the background).
- ITCAIM alveolar drawings are incomplete on purpose (the mask is meant to replace them); coverage vs hand drawing is
  only a plausibility check.
- reg008 tears crossing themselves (warned by the importer).

## Hop statistics: current definition and the planned change
- Now: per A cell the BFS hops to the nearest B cell in the cut graph; observed = mean over A cells; shuffle = labels
  permuted within the region (graph fixed), 20 times, mean of the 20 means; statistic `log2(observed / shuffled)`.
  Weaknesses (user): mean is tail-driven for skewed hop counts, one number per region is not local.
- Agreed next step (user, 2026-11-29): add **both** damped readouts as extra columns next to the current ones:
  1. **Reachable-cells normalisation**: K = cells passed in BFS order before the first B (follows area ~ hops² and the
     local density); u = 1 - (1 - p_B)^K, uniform under random labels (mean 0.5), saturates for long distances
     (40 vs 45 hops the same), one value per cell.
  2. **Random walk with restart** from each A cell: probability mass reaching B (counts the many paths; restart
     probability is a scale parameter, to be chosen/justified).
  Statistics stay one value per test unit (region/sample), formal models in R.

## Environment notes (home PC)
- WSL env `annot`, plain `python`; no pipeline runs here. C: nearly full (WSL vhdx on C:), big outputs on D:.
- Run heavy jobs one at a time (a parallel run exhausted RAM and swap and restarted WSL).
