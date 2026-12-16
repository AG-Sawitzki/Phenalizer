# Update 2026-11-30: channel order differs between TopGut slides

For: the master planning session. Found while preparing the TMA5 annotation trial (branch
`feature/annotation-trial-tma5`).

## Finding

The pipeline names page k of every slide's region TIFFs after line k of one `channelnames.txt`. That
holds only if every qptiff has its pages in the same order. It does not.

`tools/check_channel_order.py` on the HPC (2026-11-30; differing pages in
`/data/cephfs-1/work/projects/sawitzki-topgut-pcf/channel_order_check.csv`):

| Slides | Order |
|---|---|
| TMA3, TMA4, TMA5, TMA6, TMA7, TMA8, TMA9, TMA10 | same as the HPC `qptiff/channelnames.txt` (cephfs-2) |
| **TMA1 (2nd run), TMA2** | **pages 62-95 differ**: the Caveolin cycle (AF 750) was imaged earlier, at page 62 (page 95 on the other slides), so pages 62-94 hold the next marker of the list |

* Same 102 markers on every slide; pages 0-61 and 96-101 agree everywhere.
* **Two `channelnames.txt` files exist.** The HPC one fits TMA3-10. The copy on D:
  (`D:\PCF\TOP-GUT\qptiff\channelnames.txt`) has the TMA1/TMA2 order.
* The qptiff names are right: each page records the filter it was imaged through. A marker's reporter
  filter is fixed, and on every differing page the filter fits the qptiff name, not the
  channelnames.txt name. For example, TMA2 page 62 is AF 750 = Caveolin, and on the other slides CD161
  is Cy5. The tool prints this check per page.

## Impact

* **34 markers are mislabelled in TMA1 and TMA2** wherever the HPC channelnames.txt was used: pages
  62-95, among them CD8, CD68, CD14, CD117, CD103, CD34, CD11c, CD56, MPO, MUC2, Collagen IV, Tn antigen,
  CD44, TCF-1 and Caveolin. In anything made with the D: copy, TMA3-10 are the mislabelled slides
  instead. This affects feature tables (02), 03.1 and everything after, for every run.
  * To see which file a run used: in a `*_features.csv`, Caveolin before CD161 means the D: order;
    CD161 first means the HPC order.
  * The TopGut results made so far need checking.
* **Pixel data is fine.** The crops hold the qptiff pages in the qptiff order. Only the names attached
  to pages 62-95 are wrong for two slides. Nothing has to be scanned or cropped again.
* **Not affected:**
  * Tissue detection and the v2 crops: none of the tissue-finding channels (DAPI, Pan-Cytokeratin,
    E-cadherin, Podoplanin, CD147, SMA, Siglec1, Beta-actin) lies in pages 62-95.
  * The TMA5 annotation trial: TMA5 has the HPC order, and the trial's OME-TIFFs take each slide's own
    qptiff names.
  * The weekend TMA2 OME-TIFFs: they were named from TMA2's qptiff.
* **Segmentation (02.1):** the membrane channels are picked by name from channelnames.txt. TopGut's
  `segmentation` section is not set yet. Any membrane channel in pages 62-95 would read the wrong page
  on TMA1/TMA2.
* **TMA5 damaged tile:** page 91 is **CD68**, in both TMA5's qptiff and the HPC file (reg016, region
  px x 1856-2368, y 2304-2816).

## What needs adapting: per-slide channel names, read from each qptiff

`channelnames.txt` is read in these places, and all of them assume one order for all slides:

| Where | Use |
|---|---|
| `notebooks/00_setup_channelnames.ipynb`, `utils.extract_channel_names_from_qptiff` / `write_channelnames_txt` | writes the single channelnames.txt from one qptiff (dedupes names) |
| `utils.py` ~l.169 (notebook 01, tissue-finding overview) | channel name -> page index |
| `utils.membrane_channel_setup` (~l.1088, notebook 02.1) | names for SPACEc `format_CODEX` (membrane combination) |
| `utils.batch_segment_pickle_plot_then_store` (~l.1352, 02.1) | `channel_file=` passed to SPACEc `cell_segmentation`; names become the feature-table columns |
| `notebooks/02.1`, `02.2`, `03.1` | channel_file / checks of marker columns against channelnames.txt |
| `phenalizer/ome.py`, `tools/region_to_ome.py` | already per slide: `--names qptiff`; the default `check` stops on a mismatch |

Proposal:
1. **One function for the names of a slide:** `channel_names_for(qptiff)` returns the `<Biomarker>`
   list of its full-resolution pages (no dedupe: names must stay one per page; stop on duplicates).
   `phenalizer.ome.qptiff_biomarkers` already does the reading.
2. **Per-slide channel file next to the crops:** `<slide>_channelnames.txt`, written once from the
   qptiff, e.g. by the extractor (notebook 01) next to `<slide>_region_offsets.csv`, or by a small tool
   for crops that exist. 02.1 passes the region's own slide file as `channel_file` to SPACEc, so the
   feature columns carry the right names. 01, 02.1 and 03.1 look names up per slide.
3. **One common column order** in the feature tables / AnnData (e.g. the order of the majority, TMA3-10).
   Columns are matched by name, never by position. 03.1 stops if a slide's marker set differs.
4. **Guard:** `tools/check_channel_order.py` (or the same check inside 00/01) before any run. The
   global channelnames.txt is used only as the list of expected markers, never as the page order.
5. **Existing results:** decide per run whether to relabel TMA1/TMA2 columns, using the per-slide
   order (a column rename; the values are right, only the names are swapped), or to rerun 02 from those
   two slides. Relabelling needs care: a renamed column must not collide with another before the swap
   is complete.

Alternative (not recommended): new crops of TMA1 and TMA2 with pages 62-95 reordered to the common order.
Then one channelnames.txt fits all again, but the crops stop being a 1:1 copy of the qptiff pages, and the
next slide with another order would break the same way.

Verification after the change: test_run unchanged (its single slide matches its channelnames.txt), plus a
check on TMA2 that a region's feature columns equal the per-page qptiff names.
