# To-do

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
