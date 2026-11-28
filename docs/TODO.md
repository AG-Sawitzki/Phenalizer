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

## Background mask (phenalizer/background.py)

- Test on the multi-cancer TMA (many tissue types) and with Mesmer whole-cell masks; check the 4 µm margin.
- Read Mesmer masks from the 02.1 pickles (now: .npy/.npz/.tif label masks only).
- Decide whether the real ITCAIM project gets the layer now (tested on a copy only).

## QuPath display ranges and colours

- Display ranges are per region (10th / 99.95th percentile of that region). Option planned: pool the
  percentiles over regions of the same tissue type (metadata column, e.g. lung punches vs spleen/bone-marrow
  controls in ITCAIM), so that regions of one tissue are comparable by eye. Not one range per slide: bright
  control tissue would make the others look dim.
- ITCAIM channel colours: lineage table `projects/ITCAIM/channel_colors.csv` (now tab20 in channel order);
  apply by re-conversion or by setting colours in `apply_display_ranges.groovy`.

## Tissue extractor v2 (notebook 01, phenalizer/extract.py)

- Done (branch feature/extractor-v2): tile-wise reader with per-tile error log, row numbering, region map
  and offsets from the extractor. Off by default; test_run unchanged.
- TopGut re-extraction: `projects/TopGut_PCF_analysis/settings.draft.yaml` -> settings.yaml with the 10 slide
  names and cutoffs; check region_map.png per TMA, then set `regions:` with the new numbers; then re-run 02 ff.
  Writes ~2 TB of region TIFFs to cephfs-2 (46 x ~4.7 GB per TMA).
- TMA2 on the HPC: first run tools/check_qptiff_tiles.py on the HPC copy (pages 3-5); if the copy is damaged,
  copy the file again rather than living with a zeroed tile.
- `tools/check_region_map.py` (branch topgut/eosinophil) duplicates the region-map drawing; let it use
  phenalizer/extract.py once both branches are merged.


### TopGut re-extraction with extractor v2 (2026-11-26)
- Pass 1 (detection, `tools/hpc/x2_detect.sbatch`): 10 slides, same region counts as the old run, rows OK.
  Peak memory 64G (the limit): `downscale_local_mean` makes a float64 copy of the full slide. Pass 2 asks 96G.
- Pass 2 (`tools/hpc/x2_extract.sbatch TMA<n>`, one job per slide): regions "1-N" (fragments later), crops
  to scratch `/data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/extractor_v2/<TMA>/01_tissue_extract`
  (purged after 13 days!). cephfs-2 is full (14.8/15 TB): decide where the crops are stored before the purge.
- TMA2: wait for the new copy (old one renamed to ...qptiff.damaged); check sha256 18ae770b... first.
- Pass 2 done (2026-11-26), 9 slides, 1.6 TB on scratch. Checked against the old crops
  (`tools/hpc/x2_compare.sbatch`, matched by slide position; the 10 tiny crops whose old position was only
  estimated were matched by sha256): every old crop is reproduced byte for byte under its new number.
  Exceptions, as expected: TMA5 page 91 (old: all 0 in all 44 regions; new: real signal, only tile 3247 in
  reg016 zeroed) and TMA10 regions without an old crop (old run: 6 of 35).
  Old -> new numbers per slide: `$RUN/compare_old_new.csv` on scratch (copy it before the purge).
- Still to do: TMA2 (new copy, sha256 first); move the crops from scratch to storage (cephfs-2 is full);
  the fragments (e.g. TMA4 4/5, TMA9 29/30); staging + verified move as part of the extractor.
- Overlapping crops (region preview, padding 0, 2026-11-27): TMA8 027/028 (027 = haze artefact, no tissue),
  TMA9 029/030 (speck), TMA10 022/023 (broken-off piece of 022, real tissue). Kept separate on purpose (no
  merge: distances across the tear). But the overlapping stripe is in both crops, so its cells are segmented
  twice. To do (02/03): keep a cell only in the region whose watershed mask contains it (region offsets +
  the detection's region mask), or drop cells inside the other region's box.
- Handover (2026-11-27): crops stay on scratch (staging) until checked, then `tools/hpc/x2_handover.sbatch
  TMA<n>` copies them to `qptiff/01_tissue_extract` (cephfs-2) with sha256 per file. The old crops of a slide
  must be removed there first (same names, old numbering; cephfs-2 is full anyway): the user's decision.
- TMA2: new copy from D: on the HPC (2026-11-27), damaged one renamed to `...qptiff.damaged`. Check sha256,
  then `x2_extract TMA2`, then `x2_compare TMA2 --old-padding 1` (old crops: WSL run, padding 1).
