# Phenalizer

Shared code for the PhenoCycler (qptiff) analysis pipeline of AG Sawitzki. It is an adapted
version of [SPACEc](https://spacec.readthedocs.io) that runs in Python on the HPC and is
meant to end in an R/Seurat object.

This repository pools the code that used to be copied between project folders
(TopGut_PCF_analysis, TopGut_Secondments_Pim, KFO_project7). The functions now exist once,
in the `phenalizer` package, and every project imports them from there.

**Status (2026-11-16):** verified on the HPC: a full run of the test project reproduces the
earlier results bit for bit. Project values are being moved out of the notebooks into one
`settings.yaml` per project; see "Project settings" below.

## What is where

| Folder | Content |
|---|---|
| `phenalizer/` | The shared functions. `utils.py` (tissue extraction, segmentation), `preprocessing.py`, `clustering.py`, `pdo.py` (organoid finding), `directories.py` (paths from the config file). |
| `notebooks/` | Template notebooks 00 to 04. Start a new project by copying these. |
| `projects/<name>/` | One folder per project: `settings.yaml` (all project values), `config.hpc.yaml` and `config.wsl.yaml` (paths), and copies of the notebooks. `local_wsl/` holds older local notebook versions for reference. |
| `envs/` | Exports of the spacec conda environment (September 2026). |
| `tools/` | `sync_notebooks.py` (copy master notebooks into the projects), `compare_runs.py` (compare two runs), notebook output stripping for git, `region_to_ome.py` (region crops -> OME-TIFF for QuPath/Fiji; SLURM: `hpc/ome_convert.sbatch`), `qupath/` (QuPath project and annotation export scripts). |
| `docs/` | `GIT_BASICS.md` (the vocabulary and the daily routine), `MIGRATION.md` (what came from where, what is still open), [`EXTERNAL_TOOLS.md`](docs/EXTERNAL_TOOLS.md) (QuPath, Fiji: versions and scripts), [`qupath_annotation_howto.md`](docs/qupath_annotation_howto.md) (annotating region images). |

## Set up a machine (once per machine)

HPC:

```bash
cd /data/cephfs-1/work/projects/sawitzki-topgut-pcf
git clone git@github.com:AG-Sawitzki/Phenalizer.git
cd Phenalizer
bash tools/setup_git_filter.sh
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
pip install -e . --no-deps
```

WSL:

```bash
cd ~/GitHub
git clone https://github.com/AG-Sawitzki/Phenalizer.git
cd Phenalizer
bash tools/setup_git_filter.sh
# activate your local spacec environment, then:
pip install -e . --no-deps
```

`pip install -e .` links the environment to this folder instead of copying the code. After
a `git pull` the new code is used straight away; nothing needs reinstalling.
`--no-deps` stops pip from touching the packages of the spacec environment.

## Run a project

Open the notebooks **from the project folder**, for example
`projects/TopGut_Secondments_Pim/`. The config file in that folder decides where data is
read and results are written:

1. `config.yaml` if present (a personal override, ignored by git),
2. otherwise `config.hpc.yaml` on the HPC and `config.wsl.yaml` on WSL.

The first import prints which file was used, e.g.
`[phenalizer] using config: .../config.hpc.yaml`. Results never go into the repository
folder; they go to the paths in the config.

In a notebook the shared code is imported like this:

```python
from phenalizer.directories import root_path, data_path, tissue_extract_dir_01
from phenalizer import utils
from phenalizer.utils import detect_tissue_ROIs
```

## Project settings

Every value that differs between projects (tissue-finding channels and cut-offs per slide,
membrane markers with percentiles and weights, filters, clustering settings, annotation)
belongs in `projects/<name>/settings.yaml`. The notebooks contain no project values.

- Edit `settings.yaml`, then re-run the notebook cell; the cells re-read it.
- Notebooks that already read from `settings.yaml` are copies of `notebooks/`. Never edit them
  in a project folder; change the master and run `python3 tools/sync_notebooks.py`.
- Segmentation settings are kept as versions. A new attempt is a new version plus a changed
  `active:`; old versions are never edited. Each run writes `segmentation_<version>.yaml`
  next to its results.

## On the HPC

Activate the environment (login node or terminal):

```bash
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
```

After running notebooks, git may refuse to switch branches or pull because a notebook
"changed". Check what changed:

```bash
git diff --stat
```

If it prints nothing, only outputs changed (they are never committed) and this clears it:

```bash
git add -u
```

If it prints files, there is a real edit: keep it (commit) or discard it
(`git checkout -- <file>`).

MobaXterm puts a marker (`^[[200~`) in front of the first pasted line, which breaks that line.
Paste one line at a time.

After a change to code or notebooks, check that results stay the same:

```bash
python tools/compare_runs.py --new <new results> --old <earlier results>
```

The last line says `RESULT: IDENTICAL` or `DIFFERENCES FOUND`.

## Start a new project

1. Create `projects/<new_name>/` with a `settings.yaml` (copy one from another project and
   change the values).
2. Create `config.hpc.yaml` (and `config.wsl.yaml` if you work locally) from
   `notebooks/config.example.yaml`.
3. Run `python3 tools/sync_notebooks.py` to copy the notebooks in.
4. Commit and push.

## Rules that keep the copies from drifting apart again

- A function is changed in `phenalizer/`, never copied into a project folder.
- Code moves between machines only through git (commit, push, pull), never by copy-paste.
- Data, models, images and results are never committed. `.gitignore` covers the usual
  names; notebook outputs are removed automatically by the filter set up above.
