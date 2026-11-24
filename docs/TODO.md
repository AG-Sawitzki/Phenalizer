# To-do

## Pipeline (02 / 03.1 / 04)

Done on `feature/pre-topgut-fixes` (2026-11-24); all off by default, test_run IDENTICAL:
- `preprocessing.qc2_markers`: QC2 in 03.1 plots only these markers; `[]` skips QC2.
- `preprocessing.subsample_seed` (42): seeded subsample in 03.1, recorded in `uns["subsample"]`;
  separate from `clustering.seed`.
- `preprocessing.bright_cells: remove | flag`: `flag` keeps all cells with `obs["bright_flag"]`;
  drop them in 04 with `clustering.exclude: {bright_flag: [True]}`.
- `mesmer_model_dir` in config.*.yaml; 02 stops with a message if the model is missing, and with
  the region name if Mesmer returns nothing.

Open:
- Set `mesmer_model_dir` in each project's `config.hpc.yaml` on the HPC (one shared copy of
  `Mesmer_model/` in work), so project folders no longer need their own `models/`.
- TopGut tissue: decide the bright-cell workflow from the Pim try-out (`Pim_mainrun/bright_flag_test/`):
  cluster the flagged cells alone first, then exclude the noise.
- 04, marker dendrogram (`Z_markers`, correlation linkage on cluster means): would fail like the heatmap
  did if a marker is constant across clusters; same euclidean fallback if it happens.
- `tools/compare_runs.py` compares the 03 CSV and cluster labels, not `layers`, `X` or obs flags; these
  were checked by hand for the bright_cells change.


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
