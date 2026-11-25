# To-do

## Known data issues (TopGut)

- TMA2 extraction fails on the HPC at page 4 and works on WSL. Cause unknown.
- TMA5 extraction fails at page 91 on WSL and on the HPC. Cause unknown (read the page tile by tile).
- TMA2 region numbers are shifted against the QuPath core order (QuPath reg014 / reg021 = extraction
  reg013 / reg020; see `tools/check_region_map.py`, region_map.png). Metadata follow the TMA punch map
  and region numbers are attached afterwards, so check the mapping for every TMA before that.
- qptiff page order: DAPI, then cycles 1-42 in order (within a cycle ATTO550, AF750, Cy5), blanks H1 and H2.
- 3x3 px specks: 0 in many channels, DAPI normal. Artifact; origin unknown (instrument or processing).

## Eosinophil dark-zone detector (phenalizer/eosinophil.py, tools/eosinophil_scan.py)

- Done: module, scan tool, region map with exact offsets, GeoJSON export for QuPath. Regression on
  TMA2 reg014 / reg021 reproduces the feasibility counts exactly.
- Run on more TMAs on the HPC once Adrian names cores/TMAs (rich in eosinophils or aggregates).
- Check the GeoJSON import in QuPath 0.5.1 on the qptiff, and have Adrian judge candidates.
- The bright cut (60000, sum of 101 channels) is absolute and slide-specific; check it per TMA
  (summary.csv has the tissue P99 / P99.9 of the total).
- Controls (bright spots without a rim) are bright in nearly all markers, so the control shares are high
  for every marker; compare candidates and controls marker by marker, not against a fixed share.
- Candidates -> obs column: needs the Mesmer masks (`--masks`, `pdo.export_masks`).
- The zero count could be computed for free during extraction in 01.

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
