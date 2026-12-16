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

## Hierarchy (2026-11-28, evening)
- The background is the lowest layer (`phenalizer.hops.SUBORDINATE_LAYERS`): in the hop graph it cuts only outside
  every other drawn area (cut class or not), and never an edge that crosses a tear line (`reason` "background").
  Dim torn tissue along a tear therefore never cuts the graph; the hop measure stays whole across tears.
- Applied at hop time against the current annotations, not baked into the QuPath layer: changing a tear or an
  outline needs no new mask, and hand corrections of the layer are kept. `background_mask.py --annotations`
  shows the effective mask as a preview.
- ITCAIM: drawn tissue areas that include air or glass take the background away there: reg004 `bronchus` holds a
  0.22 mm² air space (the airway lumen, no `airway` drawn); the `lymphoid` areas of reg013/014/015/018 include
  0.7-1.9 mm² of the glass around the punch.
- Imported into the real ITCAIM project (backup D:\weekend\backup_itcaim_before_background_20261128_2237);
  export afterwards: hand annotations unchanged in all 18 punches.

## TopGut reg011 (Pim test TMA1) with Mesmer whole-cell masks
- 32 channels, threshold z 9.6, 98 % of the glass reference background. Crypt lumens and the mucus area (protein,
  no cells) stay tissue; background only around the tissue plus small glass pieces (<= 3000 µm²).
- Delaunay on the 5105 Mesmer cells: 3.4 % of edges cut (median 56 µm, chords across glass), 0 of 11072 short
  edges (< 15 µm).

## Multi-cancer TMA (20241017_MultiCancer_TMA_Papke, 17 channels, 36 cores; read from D:)
- Cores detected on the 1/16 DAPI overview (Otsu, grouping within ~0.1 mm; one haze blob dropped, reg015 box widened
  by hand: dim left half). Crops, rough DAPI-only cells and masks in D:/weekend/multicancer (25 GB).
- Threshold z 6.6-13.7 (median 7.7), 91-99 % of the glass reference background (reg015: lace tissue far from nuclei).
- Inside the tissue almost nothing is background (most cores <= 0.02 mm²): gland lumens (reg026, reg029, reg033),
  clefts and tears (reg003, reg005, reg022, reg024, reg036) stay tissue. Larger background only in real holes:
  the open tear of reg023 (0.24 mm²), the lace of reg015, holes in reg006, reg008, reg033.

## ITCAIM hops with the layer (v5)
- 0 of 876827 short edges (< 15 µm) cut by the background; background cuts median 36 µm; isolated cells
  2635 -> 2763. Hops to the airway/vessel lining: median 12 -> 14, max 54 -> 107 (paths follow the alveolar walls).

## Open
- Test on the multi-cancer TMA (different tissues) and on PDO cores (not on the home PC).
- Mesmer masks are in the 02.1 pickles; the tool reads label masks as .npy/.npz/.tif only.
