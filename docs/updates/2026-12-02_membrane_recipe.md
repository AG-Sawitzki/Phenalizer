# 2026-12-02 Membrane image for Mesmer: one recipe everywhere

Branch `fix/membrane-combine` (from main b4b2139). Asked by Matthias: every value of the segmentation version in
settings.yaml (membrane clip percentiles and weights, global_threshold) must be used, identically, by the
membrane preview, the test segmentation and the batch segmentation, in 02.1 and 02.2.

## What was wrong

SPACEc builds Mesmer's membrane input with its own `combine_channels` (a max projection). Our recipe was put in
by replacing that function at runtime, from three separate copies of the code:

| Copy | Recipe |
|---|---|
| `utils.membrane_channel_setup` (setup preview, preview all) | clip + weight per channel, then `global_threshold` |
| `utils.batch_segment_pickle_plot_then_store`, inner function | the same, installed only **after** the first region's segmentation (the install sat in the plotting step) |
| notebook patch cell (02.1 `5c71f3ca`, 02.2) | clip + weight per channel, then divided by the maximum: **no global_threshold** |

So in 02.1:

* the first region of every batch run was segmented with the patch cell's recipe, not the previewed one;
* the optional test segmentation of the preview region also used the patch cell's recipe, and after "preview
  all" it segmented the **last** region of that loop (the loop variable overwrote `tif`), not the preview region.

In 02.2 additionally the batch call passed no `membrane_config`: from the second region on every channel got the
fallback (50, 99.95, 1.0) instead of the tuned values, with global_threshold 99.995; its preview loop showed yet
another recipe (no global_threshold). 02.2's cells after the batch looped over its return value, which is None.

## What it is now

* `phenalizer/membrane.py` (numpy only): `make_recipe` checks the values (no defaults: a missing
  global_threshold, an empty channel list, percentiles out of range or reversed, weight <= 0, a percent value
  for global_threshold all stop), `combine_membrane` builds the image, `fingerprint` = 8 hex characters of the
  values, `check_unchanged` stops when settings.yaml no longer gives the recipe a cell was started with.
  A recipe channel missing from a region's channel file stops (before: skipped silently).
* `Settings.membrane_recipe()` = the active version's recipe; `segmentation_<version>.yaml` records its
  fingerprint (`membrane_recipe`).
* `utils.install_membrane_recipe(recipe)` replaces SPACEc's combine_channels in all three places
  (segmentation input, both mask plots) and stops if SPACEc asks for other channels than the recipe's.
  `utils.installed_membrane_image()` = md5 of the image SPACEc built last.
* `utils.batch_segment_pickle_plot_then_store(..., recipe=)` installs the recipe before **every** region.
  `utils.membrane_channel_setup(tif, recipe, ...)`. The old arguments (`membrane_config`,
  `membrane_channel_list`, `threshold_combined_membrane_precentile`, `use_combined_membrane_threshold`) are
  refused with a TypeError naming the new call.
* `utils.check_segmentation_output`: SPACEc prints its error and returns None on a failed segmentation (e.g.
  Mesmer weights not found in `models/Mesmer_model` relative to the working directory: it then tries to
  download them); the batch run and the test cell now stop there instead of pickling None.
* 02.1 and 02.2, same cells: the setup cell re-reads settings.yaml and builds `recipe`; preview all, test
  segmentation, batch and the overlay rebuild re-read settings.yaml and stop if the recipe changed (re-run the
  setup cell); the test segmentation segments the preview region and checks that Mesmer got the preview's image
  (md5). The patch cell is gone. 02.2 keeps its GPU checks and the tif_files subset; its hard-coded
  MEMBRANE_CONFIGs, the hand-written preview loop and the dead cells after the batch are gone, and its batch
  writes the segmentation record like 02.1.
* The fingerprint is printed by every step and written into every preview figure.

## Checks (WSL)

| Check | Result |
|---|---|
| unittest (all; `tests/test_membrane.py` new, 14 tests) | 183 tests OK |
| `combine_membrane` vs verbatim copies of the old batch and preview code, 4 threshold settings | byte-identical |
| 02.1 (new), all 19 test_run regions, test_run settings.yaml unchanged, vs notebook 02.1 of main e4cfd28 (`~/phenalizer_runs/2026-12-01_runner_check/nb`) | 18 of 19 regions identical (features + masks); reg004 (first batch region) differs: 18,972 vs 18,876 cells, 5.5 M mask pixels |
| the same vs the runner (`.../rn`, every region with the batch recipe) | 19 of 19 identical, reg004 included |
| recipe in every step (setup, preview all, test, batch, overlay rebuild) | one fingerprint (20d2ad5c); per-region clip values of preview all and batch identical (19 of 19) |
| test segmentation | Mesmer's membrane image md5 = the setup preview's; its table = the batch's reg011 (the preview region) |
| 02.2 (new), subset = reg005 only (so reg005 is the first batch region) | identical to reg005 of the old notebook (where it was the second region); check = reg011 |

## Consequences

* test_run's reference `02_segmentation` (`D:/.../test_run`, reg011 only, segmented as the only region = first
  region) is from the old recipe (5236 cells); with the fix reg011 gives 5279 cells. A new test_run 02 reference
  should be made with the fixed code before it is used for 02 comparisons again.
* Earlier notebook 02 runs (Pim_mainrun and others) have one region per batch run segmented with the patch
  cell's recipe. Not re-segmented; see docs/TODO.md.
* Project copies of 02.2 are local, not synced, and stop with the new utils (old arguments).
* tools/segment_regions.py (feature/parallel-segmentation) must switch to `recipe=` when main is merged into it.
