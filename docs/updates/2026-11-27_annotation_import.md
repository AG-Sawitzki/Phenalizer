# Update 2026-11-27: annotation import (branch feature/annotation-import)

For: the master planning session. From: the home WSL session (weekend package).

## Status

QuPath GeoJSON annotations -> obs columns of an h5ad copy, with a QC figure per region. Done and tested:
`phenalizer/annotations.py`, `tools/import_annotations.py`, `tests/test_annotations.py` (49 unittest tests;
`PYTHONPATH=. python -m unittest tests.test_annotations -v`; first `tests/` folder in the repo, unittest
because pytest is not in the spacec env). New files and the QuPath class list only: no change to 01-04,
settings or outputs, so no test_run re-verification. Label masks (step 3) are not done.

## Class scheme (changed with the user; `tools/qupath/create_projects.groovy`, docs/qupath_annotation_howto.md)

| layer | classes | column |
|---|---|---|
| integrity | `tear` (a **line**, drawn past the tissue edge) | `ann_integrity_piece`, `ann_integrity_tear`, `ann_tear_distance_px` |
| architecture | lumen > lymphoid > mucosa > submucosa > muscularis | `ann_architecture` |
| pathology | carcinoma > dysplasia > intestinal_metaplasia > adjacent_healthy | `ann_pathology` |
| niche | perivascular | `ann_niche` |
| exclude | artifact | `ann_exclude`, `ann_exclude_reason` |

- Pieces are no longer drawn (the large piece areas got selected while drawing other classes). The importer
  splits the cells along the tear lines; each line end is extended straight to the frame or another tear.
  No tear: the region is one piece. Gaps between cells never split (sparse ECM, unsegmented areas).
- Layers are independent; exclude is a filter, not a rank. Within a layer: the order above (a parameter);
  added labels are kept with a warning and rank last.
- Warnings: extension passing cells (line ends too early), tear separating nothing, tears crossing more
  than once (slivers become pieces), unclassified annotations, unknown layers.
- `ann_annotated`: region has a usable annotation or is listed in `annotated_regions`; NA means "outside"
  only there. The first scheme (`integrity:piece_<n>` areas) is still read.

## Tested on

- test_run reg011 (Pim PDO, old-format 03.1 h5ad, Mesmer masks): obs x, y = mask label centroids
  (pixel-index convention, 5105/5105 cells matched); the polygon test uses (x + 0.5, y + 0.5).
- KFO-p7 FF-FFPE (3 FFPE regions cut at home with `extract.TileReader` + `ome.convert_region`, 6 channels;
  cells = DAPI-peak stand-ins, no Mesmer at home): tears split the broken punches as drawn.

## Hop distances (2026-11-28; `phenalizer/hops.py`, `tools/compute_hops.py`, `tests/test_hops.py`)

- Delaunay on cell centres per region; an edge is cut where its segment meets a lumen interior
  (STRtree + DE-9IM). Optional, off by default: cut edges across tear lines (`--cut-tears`), cut edges
  longer than `--max-edge-px`. Every edge keeps its cut reason (edge CSV).
- Multi-source BFS: `hops_to_<target>` (int, -1 = unreachable, -2 = cell in an `exclude` area: left out of the graph, the area cuts edges like a lumen); `dist_to_<target>_px` = Euclidean distance
  to the nearest target within the same `ann_integrity_piece` (NaN across pieces).
- Targets for now: lining cells (centroid within N px of a lumen edge), marker-positive (asinh > threshold
  or quantile). Ring test: opposite cells of a 40-cell ring around a lumen are 20 hops apart, 2 without it.
- reg011 (Mesmer cells, 33 drawn lumens): 15283 edges, 691 cut by lumens, 95 cells isolated (inside lumens).
  Lining (15 px): 424 targets, hops up to 19; MUC1 > q0.9: 511 targets, hops up to 11.
- Delaunay also joins cells across empty space (edges up to 2287 px; 345 > 100 px). With
  `--max-edge-px 100`: hops to lining up to 36, unreachable 32 -> 59. Whether to cut long edges by
  default is open (the user's call; off for now). Across a tear, pieces stay joined by these edges
  unless `--cut-tears`.

## Per-project classes and type-pair hops (2026-11-28)

- `projects/<name>/qupath_classes.csv` drives QuPath (create_projects.groovy `CLASSES_FILE`), the importer and
  the hop tool (`--classes`): known classes, line class (tear), overlap order (row order), colours, and
  `cut_graph` (areas the hop graph does not cross). Area layers become `ann_<layer>`. No file = built-in =
  `projects/TopGut_PCF_analysis/qupath_classes.csv` (tested identical), so existing results do not change.
  `projects/ITCAIM/qupath_classes.csv`: architecture airway/vessel (lumens, cut) / bronchus / alveolar; lymphoid BALT / lymphoid.
- Type pairs (`--types COL [--n-perm N]`): one multi-source search per target type; per region and (A, B):
  mean/median/quartiles of hops from A to the nearest B, share reachable; label shuffles within the region
  compare mean hops (p closer / farther). ITCAIM test slide (18 punches, 381k cells, rough DAPI watershed,
  gated types): all pairs 15 s, 20 shuffles 2.5 min.

## Open

1. Label masks per region and layer + cross-check against Mesmer masks (step 3); doc section on the columns.
2. A QuPath "done" flag per image (empty file = not annotated, for now).
3. Real FFPE test with Mesmer cells (workstation).
