# Marker separation survey: pixel level vs cell level, 2026-11-29

Branch `feature/marker-separation` (from `feature/background-mask`). Code: `phenalizer/separation.py`,
`tools/marker_separation.py`, tests `tests/test_separation.py` (unittest, 19 tests). Outputs on
`D:\weekend\separation\<dataset>\` (CSVs, `figures/`), prototype inputs (pair lists, groups, reg011 rough mask) in
`~/weekend_annotation_import/separation/`.

**Read this first.** The cell masks on the home PC are the crudest this project will have. ITCAIM and the
multi-cancer TMA have a rough DAPI segmentation (nucleus + 5 px, `itcaim/rough_segmentation.py`); only TopGut
reg011 has a Mesmer mask. Pixel-level results do not depend on the segmentation and stand as they are.
Cell-level results on rough masks are a lower bound of what the antibodies allow. What this note delivers is the
method, working code, and the *relative* effect of feature variants and of mask quality. It gives no thresholds
and no verdicts on markers. Every cell-level statement names its mask type: **[rough]**, **[Mesmer]**.

## Method
- **Data.** ITCAIM (mouse, 37 ch, 18 punches: lung reg001-012, marrow/spleen reg013-018) [rough];
  multi-cancer TMA (human, 17 ch, 36 cores, no annotations) [rough]; TopGut reg011 (human, 32 ch) [Mesmer], and the
  same region segmented again with the ITCAIM rough method [rough]. That gives a like-for-like comparison on
  identical pixels (the pixel sample is identical in both runs).
- **Pixel level.** Tissue pixels = not background (the `background: auto` layer, plain) and not exclude areas;
  glass = background. 2x downsampled mean, asinh(raw / 150), 150,000 tissue and 50,000 glass pixels per region.
- **Cell level.** Variants per cell from the existing masks, raw means / quantiles, then asinh:
  - `mean` (whole cell, as SPACEc);
  - `erode1`, `erode2` (without the outer 1 / 2 px);
  - `core` (depth ≥ half the cell's maximum depth; depth = distance to the cell edge);
  - `ring` (outer 2 px);
  - `median`, `p90`.

  Cells in exclude areas are left out. reg011: the whole-cell mean equals the SPACEc features CSV for all
  5,236 cells (max abs diff 0.0017, max rel diff 6e-8: float precision).
- **Measures per distribution.** Two-component 1D GMM: own EM on a 4096-bin histogram of all values, three
  starts. From it:
  - Ashman's D;
  - the weight of the positive component;
  - the bimodality coefficient (BC);
  - valley depth (smoothed histogram);
  - the positive / negative median against the glass, in glass-MAD units.

  Exact zeros (`zero_share`) are left out of the fit. A fit with a component under 1 % of the values or with sd
  under 0.01 is flagged `degenerate`: such a component is a tail or a spike, and D is meaningless. These fits are
  never chosen as the best variant (before this guard, F4/80 core reached D 5.2 from 0.2 % zeros).
- **The region is the unit.** Pooled fits across regions mostly split bright from dim regions. ITCAIM marrow/spleen
  is brighter in every channel, DAPI included (median asinh 6.0 vs 5.0). The pooled ITCAIM thresholds therefore
  called 80-99 % of spleen cells and 0-5 % of lung cells "CD3e+", "CD19+" and "Epcam+" alike. Thresholds, pairs and
  spill-in use the GMM of each cell's own region. Summaries are medians over regions. The pooled rows remain in
  `separation.csv` (scope `all`, groups) and are labelled as containing between-region shifts.
- **Pairs (exclusive and nested).**
  - Per-region thresholds, rule `mean` (both whole-cell mean) and rule `best` (each marker's variant with the
    highest median D over regions).
  - Double-positive (DP) rate, observed / expected under independence.
  - Contact: a Delaunay neighbour single-positive for either marker (graph from `hops.region_graph` with the cut
    rules: lumens, exclude, background lowest in the hierarchy).
  - Split per compartment (`ann_architecture`, `ann_lymphoid`; ITCAIM, reg011).
  - Added after the first look: Spearman ρ of the two markers, threshold-free. On tissue pixels (median over
    regions) and on cells (per region, median).
- **Spill-in per marker.** Negative cells touching a positive cell (shared mask edge) vs touching none. Two
  readouts:
  - the median difference as a fraction of the pos/neg gap;
  - ring minus core of the negative cells, touching minus free (`ring_core_diff`). Spill-over from a neighbour
    raises the rim more than the centre; a cell's own weak expression raises both.
- **Outputs per dataset.**
  - `separation.csv` (scope × marker × level/variant × measures);
  - `best_variant.csv`;
  - `pairs.csv`;
  - `spillin.csv`;
  - `mask_quality.csv`;
  - `features_check.csv` (reg011);
  - figures:
    - `figures/markers/<marker>.png`: pixel, glass and the 7 cell variants. The panels are pooled, plus all
      regions centred on their own thresholds.
    - `figures/overview_D_<scope>.png`: heatmap; `!` marks a degenerate fit.
    - `figures/D_by_region_{pixel,mean}.png`.
    - `figures/pairs/*.png`: hexbins relative to the region threshold, contact vs no contact, rules mean and best.

## Mask quality (per region: median [min-max]; area in µm²)

| | ITCAIM [rough] | multi-cancer [rough] | reg011 [Mesmer] | reg011 [rough] |
|---|---|---|---|---|
| cells | 18.2k [3.4k-51k], 375k kept | 10.1k [5.9k-24.7k], 408k | 5,190 | 3,497 |
| cells / mm² tissue | 6,460 [4,500-11,000] | 3,720 [2,440-8,260] | 6,150 | 4,144 |
| area q05 / median / q95 | 37 / 77 / 193 | 40 / 104 / 233 | 20 / 87 / 172 | 46 / 122 / 286 |
| share < 25 µm² | 0.6 % [0.3-3.6] | 0.4 % [0.1-1.5] | 7.3 % | 0.1 % |
| share > 400 µm² | 0.2 % [0.0-1.0] | 0.25 % [0-2.8] | 0.08 % | 1.2 % |
| share without a DAPI-bright core | 0.0 % [0-9.6] | 0.5 % [0-61] | 1.5 % | 2.6 % |

"Without a DAPI-bright core" means the cell's DAPI p90 is below the pixel-level DAPI GMM threshold of its region.
The outliers: multi-cancer reg023 (61 %, the core with the open tear), reg020 (40 %), reg024 (29 %); ITCAIM reg016
(9.6 %). On the same tissue the rough method finds 33 % fewer cells than Mesmer, and they are larger. Mesmer has
more very small cells.

## Results (numbers)

All values are medians over regions, non-degenerate fits.

**Pixel level (no segmentation)**
- Markers with D > 2:
  - reg011: 29 / 32, median D 3.56;
  - ITCAIM: 21 / 37, median 2.09;
  - multi-cancer: 9 / 17, median 2.05.
- Highest:
  - reg011: SOX2 5.6, CD147 4.7, E-cadherin 4.4, Galectin9 4.4, b-Catenin1 4.3;
  - ITCAIM: Vimentin 3.2, CD69 2.9, CD36 2.9, Caveolin 2.8, CD3e 2.7;
  - multi-cancer: Keratin 14 3.1, b-Catenin1 2.7, Beta-actin 2.6, DAPI 2.5.
- Lowest:
  - reg011: SleA 1.4, Galectin1 1.8, TFF2 1.8;
  - ITCAIM: S100A9 1.5, CD68 1.6, CD206 1.7, FoxP3 1.7;
  - multi-cancer: PD-L1 0.8, PD-1 1.4, CD68 1.4.
- Positive medians are 9-49 glass MADs above the glass.
- Valley depth at pixel level is > 0 only for a minority of markers: ITCAIM 9, multi-cancer 3, reg011 26.

**Cell level vs pixel level (D of the whole-cell mean / pixel D, per region × marker)**

| dataset | median ratio | IQR | share > 1 |
|---|---|---|---|
| ITCAIM [rough] | 0.79 | 0.42-1.11 | 0.33 |
| multi-cancer [rough] | 0.86 | 0.41-1.16 | 0.38 |
| reg011 [Mesmer] | 0.39 | 0.29-0.62 | 0.07 |
| reg011 [rough] | about the same (the cell D is equal, see below) | | |

- Markers with cell D (mean) > 2: ITCAIM 4 (Epcam 3.2, CD31 2.9, Caveolin 2.1, S100A9 2.1); multi-cancer 4
  (Pan-CK 2.8, b-Catenin1 2.3, E-cadherin 2.3, EpCAM 2.0); reg011 [Mesmer] 5 (T antigen, Lewis Y, MUC1, Ki67, MUC6).
- reg011 Pan-Cytokeratin: pixel 3.75, cell 0.02 [Mesmer] and 0.47 [rough]. The cells form one peak around asinh 2.7.

**Rough vs Mesmer, same pixels (reg011)**
- D of the whole-cell mean, Mesmer / rough: median 0.98 (IQR 0.88-1.05; Mesmer higher in 47 % of 30 markers).
- Median D over markers: mean 1.54 vs 1.54; best variant 1.62 [Mesmer] vs 1.77 [rough].
- Exclusive pairs, cell ρ (mean): Mesmer lower than rough in all 4 comparable pairs, by 0.05-0.08:
  - E-cadherin/Vimentin 0.75 vs 0.83;
  - E-cadherin/Galectin 10 0.72 vs 0.80;
  - Pan-CK/Vimentin -0.02 vs 0.05;
  - Pan-CK/Galectin 10 0.01 vs 0.07.
- With the best variants: Pan-CK/Vimentin -0.13 [Mesmer] vs 0.12 [rough]; Pan-CK/Galectin 10 -0.10 vs 0.12.
- Spill-in ring - core: 0.119 [Mesmer] vs 0.131 [rough].

**Feature variants (D of variant / D of mean, per region × marker; median, share > 1)**

| | erode1 | erode2 | core | ring | median | p90 |
|---|---|---|---|---|---|---|
| ITCAIM [rough] | 0.99, 0.42 | 0.98, 0.39 | 0.95, 0.42 | **1.04, 0.59** | 1.00, 0.50 | 0.99, 0.48 |
| multi-cancer [rough] | 0.99, 0.40 | 0.98, 0.40 | 0.92, 0.38 | **1.03, 0.59** | 1.03, 0.56 | 1.06, 0.56 |
| reg011 [Mesmer] | 1.00, 0.50 | 1.01, 0.53 | **1.03, 0.66** | 0.98, 0.37 | 1.01, 0.57 | 0.99, 0.47 |
| reg011 [rough] | 1.00 | 1.01 | 0.98 | 1.01 | 1.03 | 0.99 |

- Best variant (the variant with the highest median D):
  - ITCAIM: ring 10, median 10, p90 8, core 6, mean 2, erode2 1;
  - multi-cancer: ring 9, p90 6, mean 1, core 1;
  - reg011 [Mesmer]: ring 10, core 9, p90 8, median 4, erode2 1.
- Single markers change a lot:
  - ITCAIM CD8: mean 1.64, core 2.50;
  - ITCAIM S100A9: mean 2.05, core / p90 2.46;
  - multi-cancer E-cadherin: mean 2.25, p90 3.11;
  - reg011 [rough] Ki67: mean 1.55, median 3.53;
  - reg011 [rough] CD15: mean 1.31, median 3.52;
  - reg011 [rough] MUC5AC: mean 0.44, p90 2.32;
  - reg011 [Mesmer] SleA: mean 0.50, p90 2.99.

**Pairs**
- Positive fractions from the per-region cell GMM are mostly 20-80 %. DP observed / expected:
  - exclusive pairs 0.9-1.6 (ITCAIM), 0.9-1.5 (multi-cancer), 0.7-1.3 (reg011 [Mesmer]);
  - nested pairs 1.1-1.9.
- Spearman ρ, exclusive vs nested (median over pairs):

  | | pixel, exclusive | pixel, nested | cell (mean), exclusive | cell (mean), nested |
  |---|---|---|---|---|
  | ITCAIM | 0.70 | 0.72 | 0.54 [rough] | 0.71 [rough] |
  | multi-cancer | 0.52 | 0.60 | 0.51 [rough] | 0.66 [rough] |
  | reg011 | 0.78 | 0.77 | | |

- ITCAIM CD3e/CD19: pixel ρ 0.95, cell 0.91 (mean) and 0.58 (best: CD3e core, CD19 ring) [rough].
- Contact: DP cells have a single-positive neighbour of either marker in 30-90 % of cases. Single positives touch
  the other single positive in 1-60 %. The DP rate is *lower* in cells with such a contact than in cells without
  (e.g. ITCAIM CD45/Epcam 0.25 vs 0.70).

**Spill-in.** `ring_core_diff` > 0 for 86 % (ITCAIM), 100 % (multi-cancer), 100 % (reg011 [Mesmer]) and 97 %
(reg011 [rough]) of the markers, median 0.055 / 0.065 / 0.119 / 0.131 asinh. The median-difference index is
0.37-0.50 of the gap.

## Interpretation

**Pixel level.** Most lineage markers show a positive population well above the glass (9-49 glass MADs), but
bimodality with a real valley is the exception. The pixel distribution mixes negative cells with tissue without
cells (lumen protein, mucus, matrix). In reg011 the second group is the "negative" component: crypt mucosa with
mucus and glycans. That explains the high pixel D there, but it does not separate positive from negative *cells*.
Pixel D is therefore not an upper bound for cell D in the strict sense: averaging over a cell removes pixel noise,
and cell D exceeds pixel D in a third of region × marker cases.

**How much the cell level loses.**
- On rough masks the median loss is 14-21 % of D (ITCAIM, multi-cancer).
- In reg011 it is 61 %. That loss is not the Mesmer mask: the rough mask on the same pixels gives the same cell D
  (ratio 0.98). It comes from the tissue: every cell sits in or next to epithelium, so Pan-CK, E-cadherin and the
  glycans are on every cell.
- From this data, mask quality hardly changes the separation of single markers.
- It does change the mixing of exclusive pairs. Mesmer gives lower co-variation of exclusive markers, and with
  the best variants it is the only mask where Pan-CK and Vimentin / Galectin 10 become anti-correlated, as
  exclusive lineages should be.
- One region with one panel: a direction, not a size.

**Feature variants.** Across markers they change D by only a few percent. The direction follows the mask:
- On rough masks (nucleus + 5 px) the ring is best. The outer rim is cytoplasm / membrane, while the nucleus
  dilutes membrane markers.
- On Mesmer whole-cell masks the core is best. The ring is the cell border and collects the neighbours.

For single markers a variant can matter a lot (CD8, S100A9, Ki67, CD15, MUC5AC, SleA, E-cadherin above). The
large jumps with p90 / median should be checked visually in `figures/markers/` before they are used: some may sit
on a small component just above the 1 % guard.

**Pairs.** Neither DP rates nor contacts can be interpreted yet. The per-region cell GMM splits distributions that
are mostly unimodal, so the thresholds don't mark lineage. Exclusive and nested pairs show the same DP excess, and
contact is dominated by clusters of DP cells.

The threshold-free ρ shows why. Tissue pixels and cells co-vary in all channels together: there is a common factor
of cell / tissue density, thickness or autofluorescence. Pixel ρ of exclusive pairs (0.52-0.78) is as high as that
of nested pairs. The antibody level itself carries this factor, so it is not something the segmentation adds. The
drop from pixel to cell ρ for exclusive pairs (ITCAIM 0.70 → 0.54 → 0.45 with the best variants) shows the cell
level and the variants reducing it. With [rough] masks it does not go away.

**Spill-in.** Negative cells next to a positive cell have a brighter rim than core, for nearly every marker on both
mask types. That is the signature of signal from the neighbour (optical or segmentation), not of weak expression
of the cell's own. It is twice as large in reg011 as on the rough lung/spleen and TMA masks. The likely reason is
dense epithelium, not mask type, since Mesmer and rough are equal there.

**Mouse vs human.** Not separable from panel, tissue and staining: different antibodies, different tissues, one
mouse slide. Same targets, pixel D mouse vs human (multi-cancer):

| | mouse | human |
|---|---|---|
| CD8 | 2.15 | 1.75 |
| CD20 | 1.92 | 1.96 |
| CD68 | 1.59 | 1.44 |
| Ki67 | 1.76 | 1.74 |
| Pan-CK | 1.94 | 2.12 |
| EpCAM | 2.15 | 2.31 |
| FoxP3 | 1.66 | 2.16 |

Cell D (mean) [rough]: CD68 1.64 vs 0.82, FoxP3 1.70 vs 0.76, Pan-CK 1.91 vs 2.77. So no systematic species
difference at pixel level, and larger differences at cell level. That fits tissue composition (spleen vs carcinoma)
better than species.

## Partial correlation: common factor removed (added 2026-11-29, later the same day)

**Method.**
- Per region, robust z per channel (median, 1.4826 MAD).
- Common factor = the median z over all channels except the two of the pair, DAPI included. At cell level it is
  built from the whole-cell mean of all channels; the pair itself uses its rule's variants.
- Partial Spearman ρ of the pair given (a) the common factor and (b) DAPI alone.
- Median over regions; columns `{pixel,cell}_rho_partial_{total,dapi}_region_median` and `*_rho_a_total_*` in
  `pairs.csv`. Functions: `separation.robust_z`, `common_factor`, `partial_spearman`. A synthetic test checks that
  the factor masks exclusive lineages and that nested pairs stay positive.

**Numbers (median over pairs).**
- The factor is large. ρ of a marker with it, at pixel level: ITCAIM 0.93, multi-cancer 0.67, reg011 0.77-0.82.

| | pixel ρ excl / nested | pixel partial (factor) excl / nested | pixel partial (DAPI) excl / nested |
|---|---|---|---|
| ITCAIM | 0.70 / 0.72 | -0.08 / -0.04 | 0.27 / 0.30 |
| multi-cancer | 0.52 / 0.60 | 0.01 / 0.34 | 0.42 / 0.51 |
| reg011 | 0.78 / 0.78 | 0.12 / 0.34 | 0.52 / 0.55 |

| cell partial (factor), excl / nested | rule mean | rule best |
|---|---|---|
| ITCAIM [rough] | -0.13 / 0.12 | -0.10 / 0.01 |
| multi-cancer [rough] | 0.02 / 0.30 | -0.00 / 0.25 |
| reg011 [Mesmer] | 0.05 / 0.32 | -0.27 / 0.32 |
| reg011 [rough] | -0.22 / 0.32 | -0.15 / 0.36 |

- **reg011, same pixels, per pair.** Pan-CK vs Vimentin: pixel partial 0.00. Cell partial (best):
  -0.37 [Mesmer], -0.24 [rough]. The same holds for the other Pan-CK pairs:
  - Pan-CK/Galectin 10: -0.29 [Mesmer] vs -0.18 [rough];
  - Pan-CK/CD34: -0.27 [Mesmer] vs -0.15 [rough].
- **Exclusive pairs that stay positive after the factor (pixel partial).**
  - ITCAIM CD3e/CD19 0.60: positive in all 18 regions, higher in lung (0.52-0.78) than in marrow/spleen
    (0.46-0.55), and highest in the cell core (core/core 0.41-0.87) [rough].
  - ITCAIM Ly6g/F4/80 0.45: in every region.
  - reg011 E-cadherin/Vimentin 0.37 and E-cadherin/Galectin 10 0.23.
  - multi-cancer CD20/FOXP3 0.26.
- CD3e is Cy5 and CD19 is AF 750 (qptiff metadata): not the same filter. The qptiff has no cycle tag.
- **Nested pairs.** In ITCAIM, CD45 behaves like the factor: CD3e⊂CD45 pixel partial -0.17, CD19⊂CD45 -0.22. In
  the marrow/spleen punches nearly every cell is CD45+.

**Interpretation.**
- The shared factor carries most of the raw co-variation at the antibody level. DAPI alone removes only part of
  it, so it is more than nuclear density.
- Once it is removed, exclusive pairs fall to about 0 at pixel level, and nested pairs stay positive in the human
  data (0.34). So the panels do carry lineage information that the raw correlations hid.
- At cell level, exclusive pairs become as low as or lower than at pixel level. Segmentation does not add mixing
  once the factor is removed; averaging over cells sharpens the exclusivity.
- On the same pixels, Mesmer with the best variant gives the most negative exclusive correlations. That is the
  only mask effect this data shows, and it is consistent with the earlier raw ρ.
- CD3e/CD19 and Ly6g/F4/80 couple at the antibody level in every ITCAIM punch, most strongly in lung, where T/B
  contacts are rare. Mixed pixels at cell contacts don't explain that. Candidates:
  - carry-over between cycles;
  - a shared non-specific (e.g. nuclear or Fc-mediated) signal;
  - unmixing / autofluorescence subtraction.

  To check on the workstation: the cycle plan and the raw cycle images. Until then, do not use these two pairs as
  exclusivity controls.
- In marrow/spleen, CD45 is on nearly all cells, so a nested pair with CD45 can't be tested there.

## Factor-adjusted thresholds (added 2026-11-29, evening)

**Method.**
- Per region and marker, the residual = value minus the median curve of that marker over the common factor.
  - The factor is the median robust z of all other channels.
  - The curve is the medians in 50 quantile bins of the factor, interpolated; no linear model.
- GMM per region on the residuals:
  - pixel level;
  - cells, whole-cell mean and best variant (`separation_adjusted.csv`).
- Pairs and spill-in also with rules `mean_adj` / `best_adj` (thresholds from those fits; `pairs.csv`,
  `spillin.csv`); `d_*_adj_region_median` in `best_variant.csv`.
- Function `separation.factor_residual`. A synthetic test checks that it recovers a lineage hidden under a strong
  shared factor.

**Numbers (medians over regions, then over markers / pairs).**

| | pixel D raw → adj | cell D (mean) raw → adj | markers with higher cell D after adj |
|---|---|---|---|
| ITCAIM [rough] | 2.09 → 0.46 | 1.60 → 0.99 | 2 / 37 |
| multi-cancer [rough] | 2.05 → 0.67 | 1.72 → 0.64 | 2 / 17 |
| reg011 [Mesmer] | 3.56 → 0.20 | 1.52 → 0.73 | 5 / 32 |
| reg011 [rough] | 3.56 → 0.20 | 1.54 → 0.60 | 9 / 32 |

| DP observed / expected, rule mean → mean_adj | exclusive | nested |
|---|---|---|
| ITCAIM [rough] | 1.23 → 0.87 | 1.16 → 0.99 |
| multi-cancer [rough] | 1.27 → 1.00 | 1.35 → 1.22 |
| reg011 [Mesmer] | 1.13 → 0.78 | 1.13 → 1.18 |
| reg011 [rough] | 1.08 → 0.77 | 1.14 → 1.16 |

- **ITCAIM exclusive pairs after adjustment** (obs/exp, mean_adj) [rough]: CD45/PanCK 0.47, CD4/CD8 0.43,
  Epcam/CD31 0.80, TCRab/TCRgd 0.83. Still above 1: Ly6g/F4/80 1.44 and CD3e/CD19 1.19 (the two coupled pairs).
- **Multi-cancer exclusive** [rough]: Pan-CK/CD8 0.70, Pan-CK/CD68 0.65, E-cadherin/CD20 0.70. Among immune pairs:
  CD8/CD20 1.09, CD8/CD68 1.27, CD20/CD68 1.16, CD20/FOXP3 1.21.
- **Positive fractions after adjustment**: multi-cancer CD8 8 %, CD68 15 %, CD20 18 % [rough]. ITCAIM CD4 8 %,
  CD8 17 %. They were 20-80 % before.
- **Contact, exclusive pairs (mean_adj).**
  - DP cells with a single-positive neighbour: 77 % (ITCAIM), 94 % (multi-cancer), 94 % (reg011 [Mesmer]).
  - Single positives touching the other single positive: 21-54 %.
  - DP rate with vs without contact: multi-cancer 5.0 % vs 1.4 %; ITCAIM 20.5 % vs 43.7 %; reg011 21 % vs 30 %.
- **Spill-in.** The index falls from 0.37-0.50 to 0.30-0.36. ring - core stays (ITCAIM 0.047, multi-cancer 0.062,
  reg011 0.081 [Mesmer] / 0.078 [rough]).

**Interpretation.**
- **The common factor is partly biology.**
  - At pixel level, removing it takes most of the separation away in all three panels. The pixel "positives" are
    largely where there is dense, cellular tissue, and that is what the factor measures.
  - In panels dominated by one lineage the factor *is* that lineage. In reg011 most channels are epithelial
    glycans / mucins. In the carcinoma cores 6 of 16 channels are epithelial (Pan-CK, EpCAM, E-cadherin, Keratin 14,
    b-Catenin1, Beta-actin): their cell D falls from 2.0-2.8 to 0.5.
  - The adjusted values are therefore not suitable for calling single markers positive.
- **For pairs the adjustment is the right lens.** Exclusive pairs fall below independence and nested pairs stay
  at or above it, in all four data sets. Before adjustment, both were above 1.
  - In the multi-cancer TMA the positive fractions become plausible.
  - There the double positives sit at contacts: 94 % have a single-positive neighbour, and the DP rate is 3.5x
    higher with contact. That is the expected signature of double positives from spill-over or segmentation, not
    of real double lineage.
  - In ITCAIM and reg011, positive fractions remain around 40-60 % for many markers, and the contact readout stays
    reversed. Single-population markers are still split there.
- **Mask type.** On reg011 [rough] and [Mesmer] the adjusted pair numbers are the same: exclusive obs/exp 0.77 vs
  0.78. That agrees with the earlier result: on these pixels the mask changes single-marker separation hardly at
  all, and pair exclusivity only slightly.
- **The coupled ITCAIM pairs stay coupled after the adjustment**: Ly6g/F4/80 1.44, CD3e/CD19 1.19. That supports a
  channel-level cause (see above).

## Limitations
- Mesmer on one region only (reg011, gut mucosa, glycan panel). The comparison with Mesmer needs ITCAIM or the
  multi-cancer TMA segmented on the workstation; then re-run `extract` with `--mask-type Mesmer`.
- The 2-component GMM is the wrong model for markers on nearly all or nearly no cells in a region. D and the
  threshold are then descriptive only (see `w_pos`, `valley`, `degenerate`).
- Tissue pixels include tissue without cells, so the pixel level measures antibody signal vs tissue background,
  not vs negative cells.
- "Without a DAPI-bright core" uses a per-region pixel DAPI threshold. In dense nuclear regions that threshold is
  high (multi-cancer reg023, reg020).

## Next
1. ~~Remove the common factor before comparing pairs~~ and ~~factor-adjusted thresholds~~: done (sections above).
2. A factor that is technical, not biological: build it only from channels outside the pair's lineages (e.g. for
   an epithelial vs immune pair, leave out every epithelial and immune channel), or from channels chosen per panel
   as technical references. Then repeat the adjusted pairs. Adjusted values only for pairs / DP, never for
   single-marker calls.
3. A 1-component vs 2-component test per region (BIC), so that "no second population" is reported instead of
   being split (still the main reason for 40-60 % positive fractions in ITCAIM / reg011).
4. Mesmer masks for ITCAIM / multi-cancer from the workstation, then repeat the like-for-like comparison on more
   tissues.
5. Check the large single-marker variant gains in the figures.
6. CD3e/CD19 and Ly6g/F4/80 coupling: cycle plan and raw cycle images (workstation).
