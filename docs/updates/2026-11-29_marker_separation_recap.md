# Marker separation survey: recap of the whole process (2026-11-29)

Short version of `2026-11-29_marker_separation.md` (all numbers, methods, tables), in the order the work was done.
Figures: `C:\weekend\handover\separation_recap\` (also `D:\weekend\separation\recap\`); this file is copied
next to that folder, so the image links work there. The script that makes them is
`~/weekend_annotation_import/separation/recap_figures.py`. Code on `feature/marker-separation`
(`phenalizer/separation.py`, `tools/marker_separation.py`, `tests/test_separation.py`, 23 tests).

**Data quality first.** Only TopGut reg011 has a Mesmer mask. ITCAIM, the multi-cancer TMA and a second reg011 run
use a rough DAPI segmentation (nucleus + 5 px). Pixel-level results do not depend on masks. Cell-level results on
rough masks are a lower bound. What this delivers is the method and *relative* effects. It gives no thresholds and
no verdicts on markers. Cell-level statements carry **[rough]** / **[Mesmer]**.

## The question
Where is positive / negative separation of a marker lost: at the antibody (pixel level, no segmentation), or at
the segmentation / per-cell feature (cell level)? And do exclusive lineages (e.g. T vs B) stay apart and nested
ones (CD8 in CD3) stay together?

## What was built, step by step

| step | what | output |
|---|---|---|
| 1 | lineage markers and pairs: all channels, exclusive and nested pairs per panel | `*_pairs.csv` |
| 2 | pixel level: tissue and glass pixels per region, 2-component GMM (own EM), Ashman's D, valley, glass units | `separation.csv` |
| 3 | cell level: 7 feature variants per cell from the masks (mean as SPACEc, erode1/2, core, ring, median, p90); reg011 checked against SPACEc (identical) | `separation.csv`, `best_variant.csv` |
| 3b | mask quality numbers, and a rough mask for reg011 for a like-for-like comparison with Mesmer | `mask_quality.csv` |
| 4 | pairs: DP rate obs/exp, contacts over the cut Delaunay graph, spill-in (ring vs core), per compartment | `pairs.csv`, `spillin.csv` |
| 4a | per-region thresholds (pooled fits split regions, not cells) | |
| 4b | partial correlation given the common factor | `pairs.csv` columns |
| 4c | factor-adjusted thresholds | `separation_adjusted.csv` |
| 4d | which factor: median, floor, lineage (technical), DAPI; side-specific contacts | `factors_pairs.csv` |
| 5 | channel signal table (reagent QC view) | `channel_signal.csv` |

Run as `extract` (heavy, once per dataset) → `analyse` → `factors`; one dataset at a time.

## 1. Antibody vs segmentation

![pixel vs cell](separation_recap/01_pixel_vs_cell.png)

- Pixel D > 2 for most markers (reg011 29/32, ITCAIM 21/37, multi-cancer 9/17).
- Cell D is lower: median cell/pixel 0.76-0.79 on the rough masks, 0.39-0.41 in reg011.
- The reg011 loss comes from the tissue, not the mask: rough and Mesmer give the same cell D (ratio 0.98).
  Every cell there sits in or next to epithelium.

## 2. Feature variants and masks

![variants](separation_recap/02_feature_variants.png)

- Variants change D by a few percent across markers. Ring is best on rough masks (the rim is cytoplasm); core is
  best on Mesmer (the rim collects the neighbours). Single markers can jump (ITCAIM CD8 mean 1.64 → core 2.50).

![masks](separation_recap/03_masks_reg011.png)

- Same pixels, two masks: rough finds a third fewer, larger cells. Mask quality numbers per dataset are in the note.

## 3. The region is the unit

![thresholds](separation_recap/04_itcaim_region_thresholds.png)

- ITCAIM marrow/spleen is brighter in every channel, DAPI included. Pooled thresholds called 80-99 % of spleen
  cells positive for everything. All thresholds are now per region; summaries are medians over regions.

## 4. A common factor drives the co-variation

![partial](separation_recap/05_partial_correlation.png)

- Raw: every pair correlates (pixel ρ 0.5-0.8), exclusive as much as nested.
- After removing the median of all other channels: exclusive pairs fall to about 0, nested pairs stay positive
  (human data 0.34). Mesmer with the best variant gives the most negative exclusive ρ (Pan-CK/Vimentin -0.37 vs
  -0.24 [rough]).

![adjusted](separation_recap/06_factor_adjusted.png)

- Thresholds on factor-adjusted values: single-marker separation mostly disappears. The factor carries the
  dominant lineage of the panel (reg011: epithelial glycans). For pairs, exclusive pairs fall to or below
  independence and nested pairs stay above it.
- Conclusion at that point: adjusted values for pairs only, never for single-marker calls.

## 5. Which factor? (latest step)

![factors](separation_recap/07_factor_definitions.png)

- Four pair-specific factors: median (all other channels), floor (25th percentile), lineage (only channels
  outside both markers' lineages), DAPI.
- **Robust:** nested > exclusive under every factor in all four data sets.
- **Not robust:** whether exclusive pairs fall below 1. With the median and floor factors part of that is made by
  the adjustment: the factor contains partner channels of both lineages, and conditioning on it pushes the two
  apart (a Berkson / collider effect). With the lineage factor exclusive pairs sit at 0.93-0.97 (ITCAIM, reg011).
- DAPI alone hardly changes anything, so the factor is more than nuclear density.
- For single markers the floor factor keeps the most separation (reg011 87-97 % of cell D).
- Use the lineage factor for pairs; for single markers, if anything, the floor factor.

## 6. Where are the double positives?

![contacts](separation_recap/08_dp_contacts.png)

- The first contact readout (a neighbour single-positive for *either* marker, 94 % of DP cells in multi-cancer)
  was mostly layout: in an epithelium every cell touches Pan-CK+ cells. That claim is withdrawn.
- Side-specific: DP cells touch the other marker's single positives about twice as often as single positives do,
  but nested pairs show the same. So contacts don't separate spill-over from clustering on these masks.
- The map (multi-cancer reg002, Pan-CK / CD8) shows DP cells inside the epithelium, away from CD8 cells: epithelial
  cells whose CD8 residual crosses the threshold. A threshold / reagent problem, not a neighbour.

## 7. Antibodies: signal, dip, and the ITCAIM coupling

![channels](separation_recap/09_channel_signal.png)

- A dip between positive and negative pixels is the rule only in reg011 (25/32 channels). ITCAIM (7/37) and
  multi-cancer (1/17) have similar signal above glass, but the positives raise the tail instead of forming a peak.
  Weak or aged reagents do this. So do sparse positives and tissue type; these data can't separate them.
- Your point (mouse antibodies behave worse; the same channel a year later has a much worse I/σ(I)) fits ITCAIM.
  It needs a per-run log on a reference tissue to be tested: see "Next".

![one vs two](separation_recap/10_one_vs_two.png)

- A per-region 1- vs 2-population test was tried and dropped. On one channel a heavy-tailed single population and a
  small positive group are not identifiable. The negative reference has to come from outside the channel.

![CD3e CD19](separation_recap/11_itcaim_cd3e_cd19.png)

- ITCAIM CD3e / CD19 (exclusive) stay coupled under every adjusted factor (obs/exp 1.21-1.39; pixel partial up to 0.78).
  In reg009 both channels show a nuclear pattern that follows DAPI (ρ 0.84 / 0.83 over the punch, 0.90 / 0.91 in
  the window), more than nuclear Ki67 does (0.53). A shared nuclear signal, not T/B mixing.
- Candidates: non-specific nuclear binding of aged conjugates; carry-over between cycles. Optical DAPI bleed into
  Cy5 / AF 750 is unlikely. Ly6g / F4/80 (also coupled) needs the same check.

## What holds, what doesn't

**Holds:**
- pixel level separates most markers;
- the cell level loses some of it, more through tissue than through mask type;
- the region is the unit;
- a common factor dominates raw co-variation;
- nested > exclusive once it is removed;
- CD3e / CD19 in ITCAIM is a channel problem.

**Does not hold:**
- pooled thresholds;
- factor-adjusted single-marker calls;
- "DP sit at contacts = spill-over" (layout);
- a single-channel test for one vs two populations.

**Open, for the workstation:**
- Mesmer masks for ITCAIM and multi-cancer, then the like-for-like mask comparison on more tissue;
- the cycle images for CD3e / CD19 and Ly6g / F4/80.

## Next
1. Cycle images: CD3e, CD19, Ly6g, F4/80 vs DAPI in each cycle (carry-over, nuclear background). Until then, don't
   use these pairs as exclusivity controls.
2. Reagent QC log: `channel_signal.csv` (pixel D, valley, signal in glass MADs) per run, ideally on one reference
   tissue on every slide (e.g. a spleen punch), so ageing of the same antibody shows up across runs.
3. Negative references from outside the channel (exclusive-lineage cells, negative-control tissue) instead of a
   1- vs 2-population test.
4. Mesmer masks for ITCAIM and multi-cancer; then repeat `extract` with `--mask-type Mesmer` and compare.
