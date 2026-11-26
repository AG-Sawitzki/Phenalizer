# To-do

## Known data issues (TopGut)

- TMA2 extraction fails on the HPC at page 4 and works on WSL; TMA5 fails at page 91 (0-based) on both.
  Same error in both: `ImcdError: imcd_lzw_decode returned IMCD_LZW_TABLE_TOO_SMALL`.
  HPC tile check of 2026-11-25 (`tools/hpc/eos_tile_check.sbatch`, imagecodecs 2025.3.30, tifffile 2025.5.10,
  same versions as WSL): exactly **one** failing tile per slide, neighbouring pages clean.
  - TMA5 page 91 (CD117): tile 3247 of 9576 (row 45, col 7, pixels y 23040-23551, x 3584-4095), inside
    region reg018 (left column). Fails on the HPC **and** on the D: copy (tile md5 on D:
    9f57390bee4e4ed3ad1732912fcdaf3c): damaged at the source, not in the copy.
  - TMA2 page 4: tile 5455 (row 75, col 55, y 38400-38911, x 28160-28671), outside every region. Fails on
    the HPC, **decodes on the D: copy** (same offset 17162427153, same 110396 bytes, same file size
    336896078511; tile md5 on D: 98b1cbeb4415aa9ae94a958d198cd827). So the HPC copy of TMA2 was altered in
    transfer. A changed LZW tile only fails when the change breaks the decoder; otherwise it decodes to wrong
    pixels without an error. To do: compare whole-file checksums of the HPC copies with the originals
    (all 10 TMAs; at least TMA2 and TMA5 against D:), and re-copy TMA2.
  - Region TIFFs on the HPC (`tools/hpc/eos_zero_pages.sbatch`, 2026-11-26): TMA2 page 4 has normal signal
    in all 46 regions (same values as the D: crops; the damaged tile 5455 lies outside every region).
    **TMA5 page 91 (CD117) is entirely 0 in all 44 regions** (pages 90 and 92 normal). Everything built on
    the TMA5 crops is affected: the dimple image, the old feature tables, CD117 in the eosinophil scan.
    Fix: re-extract TMA5 with extractor v2 (reader: tiles); then only tile 3247 (in reg018) is 0.
  - Whole-file sha256 (2026-11-26):
    TMA2 HPC 44eccfe29af2435cb08b0e48d684f9586c77a3c7bf15eeefd681478971235b0c,
    TMA2 D:  18ae770b5c44e9723a3c3515b60c35879f3dbfad6cf64ef69128c5abcfd0807b  -> **differ**: HPC copy damaged;
    TMA5 HPC = D: fbe6bed5157d2e7dace4f8814073d59176aa58279d7ddd48598ba1576920704b (identical; the damaged tile
    3247 is in the original). To do: copy TMA2 from D: to the HPC again and check the sha256 before the v2
    extraction. The other 8 TMAs: compare the HPC sha256 with their originals (where are they?).
- Region maps of the 10 TMAs (HPC, 2026-11-25): all regions found, most exact. Flags worth a look:
  TMA4 reg003/reg004 overlap (both not_exact), TMA8 reg023/reg027 overlap; not_exact with score > 1 and
  0 blobs are small crops (debris or edge pieces, e.g. TMA3 reg001, TMA9 reg026): the score is meaningless
  on a near-empty patch. multi_blob = a core in two pieces (or two punches), e.g. TMA8 reg023/024/030/031.

## Rewrite the tissue extractor (01) -- for the master planner

- **Corrupt tiles:** read pages tile by tile; a tile that fails to decode is filled (0, as now for the whole
  page, or a marker value) and logged (slide, page, tile, pixel box, error), instead of losing the page.
  Write the log next to the region TIFFs, and mark affected regions/channels so they can be masked later.
- **Region numbers left to right, top to bottom:** group the cores into rows (by y of the centre, gap
  larger than about half a core), then sort by x within each row. The current code sorts the watershed
  labels by y and x and picks the highest in each row, which mixes rows 5-8 on TMA2.
- **region_map.png and region_offsets.csv from the extractor itself** (as `tools/check_region_map.py`
  writes them): slide x/y/w/h per region, so results can be put back into QuPath, and the numbering can
  be checked against the punch map before metadata are attached.
- Then re-run the extraction of all 10 TopGut TMAs with the new code (new numbering: metadata mapping and
  downstream folders change).
- TMA2 region numbers are shifted against the QuPath core order (QuPath reg014 / reg021 = extraction
  reg013 / reg020; see `tools/check_region_map.py`, region_map.png). Metadata follow the TMA punch map
  and region numbers are attached afterwards, so check the mapping for every TMA before that.
- qptiff page order: DAPI, then cycles 1-42 in order (within a cycle ATTO550, AF750, Cy5), blanks H1 and H2.
- 3x3 px specks: 0 in many channels, DAPI normal. Artifact; origin unknown (instrument or processing).

## Eosinophil dark-zone detector (phenalizer/eosinophil.py, tools/eosinophil_scan.py)

- Done: module, scan tool, region map with exact offsets, GeoJSON export for QuPath. Regression on
  TMA2 reg014 / reg021 reproduces the feasibility counts exactly.
- Run on more TMAs on the HPC once Adrian names cores/TMAs (rich in eosinophils or aggregates):
  `tools/hpc/eos_region_maps.sbatch`, then `tools/hpc/eos_scan_tma.sbatch TMA<n>`.
- GeoJSON import works in QuPath 0.7 (reg014, 2026-11-25); points were slightly off because they sat on the
  rim centroid. Now at the bright cell beside the rims (`cell_x`, `cell_y`) + 0.5 px; check again.
  Have Adrian judge candidates.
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
