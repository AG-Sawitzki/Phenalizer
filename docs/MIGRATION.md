# Migration notes (2026-11-10)

## Where each part came from

| Part | Source |
|---|---|
| `phenalizer/utils.py` | HPC `TopGut_PCF_analysis/utils.py` (identical to the HPC Pim copy), with the three changes listed below. |
| `phenalizer/preprocessing.py` | `read_metadata_csv_auto`, `prepare_overlay_for_spacec`, `calculate_grid_layout` from `03.1_preprocessing.ipynb` (identical in all copies). |
| `phenalizer/clustering.py` | `_get_marker_values` from `04_clustering.ipynb` (identical in all copies). |
| `phenalizer/pdo.py` | `PDO_finding_from_adata`, the notebook version from WSL `~/projects/TopGut_Pim/04_clustering.ipynb` (2 Nov 2026), with a description added. |
| `phenalizer/directories.py` | New. Reproduces both former `directories.py` layouts and picks the config per machine. |
| `notebooks/` | HPC `TopGut_PCF_analysis` notebooks (the newest), plus two optional sections at the end of `04_clustering`. |
| `projects/TopGut_PCF_analysis/` | HPC notebooks and config; WSL config from `~/GitHub/TopGut_PCF_analysis`. |
| `projects/TopGut_Secondments_Pim/` | HPC notebooks and config. No WSL config existed. |
| `projects/KFO_project7/` | HPC notebooks and config; WSL config from `~/GitHub/KFO_project7`. |
| `projects/*/local_wsl/` | Local notebook versions whose code differs from the HPC version, unchanged, for reference. |
| `envs/` | From WSL `~/GitHub/TopGut_PCF_analysis` (1 Sep 2026). |

## What was changed in the code

1. **Imports in the notebooks.** `from utils import ...`, `import utils` and
   `from directories import ...` now point to the `phenalizer` package.
2. **Four helper functions moved out of the notebooks** into the package; the notebook
   cells import them instead of defining them.
3. **`utils.py`:**
   - The config is no longer read from a `config.yaml` next to `utils.py`, but through
     `phenalizer/directories.py`.
   - `extract_regions_from_spec_table` is the ITCAIM version: a region whose file cannot be
     written is skipped, its partial file removed, and the failure reported in the summary.
   - `tissue_finding_overview_all_files` is the ITCAIM version: it names channels that are
     missing from the channel list.
   - `_read_tiff_page_safe` existed but was never called. It is now used when
     `extract_regions_from_spec_table` reads a page (normal read first, single-threaded
     retry if that fails).

Nothing else in the function bodies was touched.

## What was left as it is

- **Settings are still inside the notebooks** (channel lists, cut-offs, `MEMBRANE_CONFIG`,
  filter percentiles, number of metaclusters, column names). Each project folder keeps its
  own tuned notebooks so no value is lost. Moving settings into the config files is the
  next step and should be done one notebook at a time, with a test run after each.
- **`combine_channels_with_clipping` stays in the segmentation notebooks**, because it reads
  the notebook variable `MEMBRANE_CONFIG`.
- **`04_clustering` contains a cell with R code** ("not run! this is R code!", a sceasy
  conversion to Seurat). It was already there and is kept unchanged.

## Left out

- ITCAIM notebooks and settings (one-off, hard-coded).
- `KFO_project7/FF_code_bkup`.
- The four earlier `..._from_adata` functions from WSL `~/GitHub/TopGut_PCF_analysis/utils.py`
  (replaced by `PDO_finding_from_adata`).
- All data, models, channel-name files and notebook outputs.

## First-run checklist

Nothing here has been run on data. Test with the smallest project first, before the old
folders are retired.

1. After `pip install -e . --no-deps`:
   `python -c "import phenalizer; print(phenalizer.__version__)"` prints `0.1.0`.
2. In `projects/<name>/`, run
   `python -c "from phenalizer.directories import *; print(root_path, data_path, tissue_extract_dir_01)"`
   and check that the paths are the ones you expect.
3. Run `00_setup_channelnames` and `01_tissue_extractor` on one slide. Compare the region
   overview with the one from the old folder.
4. Run `02.1`, `03.1` and `04` on one region and compare cell counts with the old run.
5. Only then stop using the old project folders. Keep them until every project has passed.

## Old locations (do not delete until the checklist has passed)

- HPC: `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/TopGut_PCF_analysis`,
  `.../sawitzki-topgut-pcf/KFO_project7`,
  `/data/cephfs-1/work/projects/sawitzki-collaborations-pcf/TopGut_Secondments_Pim`
- WSL: `~/GitHub/TopGut_PCF_analysis`, `~/GitHub/ITCAIM_restain_analysis`,
  `~/GitHub/KFO_project7`, `~/projects/TopGut_Pim`
- The repository `AG-Sawitzki/TopGut_PCF_analysis` stays as it is.
