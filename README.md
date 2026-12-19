# Phenalizer

Shared code for the PhenoCycler (qptiff) analysis pipeline of AG Sawitzki. It is an adapted
version of [SPACEc](https://spacec.readthedocs.io) that runs in Python on the HPC and is
meant to end in an R/Seurat object.

This repository pools the code that used to be copied between project folders
(TopGut_PCF_analysis, TopGut_Secondments_Pim, KFO_project7). The functions now exist once,
in the `phenalizer` package, and every project imports them from there.

**Project folders are private (since 2026-12-19).** This public repository holds the shared
code, the master notebooks, the tools, the docs and the test project `projects/test_run`.
Each real project (`projects/<name>/`: its `settings.yaml`, `config.hpc.yaml`, notebook copies
and project notebooks) lives on its own branch `project/<name>` in the private repository
`AG-Sawitzki/Phenalizer-projects`, which a clone reaches as a second remote (`private`).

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
`projects/test_run/` (or a project folder from the private repository). The config file in that folder decides where data is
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

## Running segmentation on a cluster

Notebook 02.1 segments in one process (any workstation, tuning, small runs). For many regions use notebook 02.2
or `tools/segment_regions.py` directly: one SLURM array task per region (`tools/hpc/segment.sbatch`). Both use the
same function, the same arguments and the same check as 02.1, and write the same files.

1. **Pick one node type.** Mesmer's time per region, and possibly the last digits of its output, depend on the
   CPU, so the whole array should run on one CPU model with one thread count. Look at what the cluster has:

   ```bash
   sinfo -o "%P %a %l %D %c %m %f %G"
   sinfo -N -o "%N %P %c %m %f %G" | sort -u -k2,2 -k3,3 -k6,6
   ```

2. **Put it in settings.yaml** (optional; without it the `#SBATCH` values of segment.sbatch are used):

   ```yaml
   segmentation:
     slurm:
       partition: <partition>
       constraint: <node feature from %f>
       threads: 16          # --cpus-per-task, and OMP / MKL / TensorFlow intra-op threads
       mem: 96G
       time: "08:00:00"
   ```

3. **List, submit, check** from the project folder (it holds `models/Mesmer_model`; the compute nodes cannot
   download it). In 02.2 these are the `list`, `run` and `status` cells (`MODE = "hpc"`: the run cell prints the
   sbatch command, `SUBMIT = True` submits it).

   ```bash
   cd projects/<name>
   python ../../tools/segment_regions.py list --out $PWD/../../lists/todo.txt --out-all $PWD/../../lists/all.txt --todo
   python ../../tools/segment_regions.py submit --region-list $PWD/../../lists/todo.txt --logs $PWD/../../logs/seg   # prints sbatch ...
   python ../../tools/segment_regions.py status --region-list $PWD/../../lists/all.txt --logs $PWD/../../logs/seg
   ```

   `list` shows every region with its seg_model (metadata.csv `seg_model`, or `segmentation.active` without a
   metadata section) and whether it is up to date; only missing or out-of-date regions are segmented, so
   resubmitting is safe. `status` lists what is not up to date (with the reason and the task log's last error)
   and checks that all regions ran on one CPU model with one thread count (outliers are listed).
   On WSL, `run-local` (or 02.2 with `MODE = "wsl"`) runs the list one process per region, one after the other.

Files per region: `<region>__<seg_model>_features.csv`, `masks_<region>__<seg_model>.npz` (the Mesmer label
image), `overlay_<region>__<seg_model>.npz` (the mask overlay for 03.1's QC plots, uint8 at half size), the mask PNGs, and the record `02_segmentation/_runner/<region>.done.json` (seg_model, crop size/offset/sha256,
recipe fingerprint, channel file, host, CPU, threads, package versions). 03.1 stops if any region is missing,
out of date, failed or has two sets.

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
