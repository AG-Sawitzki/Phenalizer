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

## Open

1. Label masks per region and layer + cross-check against Mesmer masks (step 3); doc section on the columns.
2. A QuPath "done" flag per image (empty file = not annotated, for now).
3. Real FFPE test with Mesmer cells (workstation).
