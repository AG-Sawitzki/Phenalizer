# Background mask (glass / air) as a QuPath layer, 2026-11-28

Branch `feature/background-mask`. Purpose: the hop graph must not cross air (lung alveoli) or glass, and
drawing every alveolus by hand is slow. The mask is computed, imported into QuPath as the layer
`background: auto`, corrected by hand there if needed, exported with the other annotations, and cut by
`tools/compute_hops.py` (`cut_graph: yes` in `qupath_classes.csv`).

## Method (`phenalizer/background.py`, `tools/background_mask.py`)
- Crop downsampled 2x (~1 µm px). Per channel: Gaussian sigma 1 µm, robust z against the glass reference
  (pixels > 40 µm from any cell-mask pixel: median, 1.4826 MAD).
- Score = max over channels (one channel with signal keeps a pixel tissue; no averaging of channels).
- Background: score < median + k MAD of the score over the glass reference (k = 6), > 4 µm from any
  cell-mask pixel, opening with a 2 µm disk, pieces >= 25 µm².
- Output per region: `<unique_region>.background.geojson` (one annotation), `.json` (parameters, threshold),
  `.png` (QC). Import: `tools/qupath/import_objects.groovy` (replaces only earlier `background: auto`).

## Tests on the ITCAIM test slide (18 punches: lung reg001-012, marrow/spleen reg013-018; rough DAPI segmentation)
Metric that matters: Delaunay edges shorter than 15 µm (neighbouring cells) cut by the mask.
- First try (mean over percentile-scaled channels, threshold between glass and tissue): 1.6 % of the short
  edges in reg001 cut; too close to the cells. Dropped.
- Quantile threshold (q99 of the score over the glass reference): unstable, z 5 to 315. The reference also
  holds tissue without nuclei (red blood cells: Ter119 in reg008; matrix/debris in reg014, reg018), and above
  ~1 % contamination the q99 is at tissue level. Dropped.
- median + k MAD: the glass score median is ~2 and MAD ~1 in every punch; k = 6 gives thresholds z 6.6-10.8.
  With 4 µm from cells: 0 short edges cut in all 18 punches for k = 3, 4, 6, 10 (2 µm: 1 edge in one punch).
  Hand-drawn lumens cut up to 8.9 % of the short edges (reg002).
- k = 6, 4 µm, opening 2 µm: 98 % of the glass reference called background (92 % in reg008: the red cells
  stay tissue); hand-drawn alveolar areas covered 58 % (median of reg001-004: the mask stays farther from
  the cells than the hand outlines); inside the marrow/spleen punches <= 0.02 mm² background.
- Not detected by design: lumens with signal (blood, mucus). Airways and vessels are still drawn.

## Open
- Test on the multi-cancer TMA (different tissues, FFPE) and with Mesmer whole-cell masks (the rough masks
  here are dilated nuclei; the 4 µm margin may need to change with real cell outlines).
- Mesmer masks are in the 02.1 pickles; the tool reads label masks as .npy/.npz/.tif only.
