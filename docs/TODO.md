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
- **Lumen readout.** Secreted markers (Tn.antigen, T.antigen, STn.antigen) sit in the lumen,
  where there are no cells, so the per-cell feature tables miss them. Build a lumen mask per
  organoid (filled organoid outline minus the Mesmer cell masks) and read the mean of these
  markers from the region TIFFs; add it to the organoid table.
