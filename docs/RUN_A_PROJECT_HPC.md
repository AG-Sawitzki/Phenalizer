# Run a PhenoCycler project on the HPC, from a folder of qptiffs

Written 2026-12-14 for the **ITCAIM main run** (`projects/ITCAIM_mainrun`), updated 2026-12-17 after its first
run. Every command is the one used for ITCAIM / TopGut (December 2026). For another project, change the five
variables in step 0 and the project name; the slide tags in the loops (`slide1`, `TMA1`, ...) are the project's own.

Start: one folder on cephfs-2 that holds the `.qptiff` files. End: a clustered AnnData, a `metadata.csv`
master, and (optionally) OME-TIFFs for QuPath annotation.

```
qptiff folder ─ 00 channel names ─ settings.yaml ─ detect job ─ (cut-offs OK?) ─ extract job ─ hand-over
   ─ metadata.csv master ─ 02.1 tuning ─ segmentation array ─ 03.1 ─ 04 ─ copy results to work
                                                            └─ OME-TIFFs for QuPath (annotations)
```

Rules that save time:

- Paste **one line at a time** in MobaXterm (it puts `^[[200~` in front of the first pasted line).
- **Scratch is purged after 13 days.** Everything under `$S` that you want to keep goes to `$R` (work).
- The code **warns, it does not block**: read the job logs. `sacct` can show `COMPLETED` when a step failed.
- Submit every job **from the worktree root** (`cd $WT`). Settings live in `projects/<name>/settings.yaml`,
  machine paths in `projects/<name>/config.hpc.yaml`. Never edit a pipeline notebook in a project folder.
- Region numbers come from the extractor (left to right, top to bottom). Metadata is bound to them. Don't
  fill metadata until the extraction of that slide is final.

## 0. Variables (every new terminal)

```bash
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
P=ITCAIM_mainrun
WT=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer_itcaim
Q=/data/cephfs-2/unmirrored/projects/sawitzki-collaborations-pcf/qptiff_ITCAIM_mainrun
R=/data/cephfs-1/work/projects/sawitzki-collaborations-pcf/ITCAIM_mainrun
S=/data/cephfs-1/scratch/projects/sawitzki-collaborations-pcf/ITCAIM_mainrun
cd $WT
```

`$Q` = qptiffs (data_path), `$R` = results to keep (root_path), `$S` = where the pipeline writes its results
(`scratch_path` in ITCAIM's config; since 2026-12-16 the key is called `results_path`, the old name is still read).
The same paths are in `projects/$P/config.hpc.yaml`; the jobs and tools read them from there, so run them from
the folder this runbook says (`$WT` for jobs, `$WT/projects/$P` for the segmentation tool).

## 1. Once: worktree, folders, Mesmer model

```bash
cd /data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer
git fetch
git worktree add ../Phenalizer_itcaim project/ITCAIM_mainrun
cd $WT
git config user.name "<your name>"; git config user.email "<your e-mail>"   # repo-local, never --global
mkdir -p $R $S logs
cp -r /data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer_topgut/projects/TopGut_PCF_analysis/models projects/$P/
ls projects/$P/models/Mesmer_model/MultiplexSegmentation
```

The compute nodes cannot download the Mesmer model, so every project folder needs this copy (ignored by git).
The main clone `.../Phenalizer` stays on `main`: Jupyter imports `phenalizer` from there, so keep it pulled
(`git -C /data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer pull`).

## 2. Check the qptiff folder

```bash
ls -lh $Q/*.qptiff
```

Wait until every copy is finished (the size stops changing; compare with the scanner PC or a sha256). A
half-copied qptiff breaks step 3. A file that must not be read: rename it (e.g. `*.qptiff.damaged`).

**No spaces in file names.** The slide name goes into every crop, region name, metadata row and QuPath file,
and the jobs find a slide by a tag that must occur as `_<tag>_` in exactly one name. Replace spaces with `_`
before step 3 (also in `_channelnames.txt` files that already exist; `-n` never overwrites):

```bash
cd "$Q" && for f in *\ *; do mv -n -- "$f" "${f// /_}"; done && ls -1 && cd $WT
```

ITCAIM 2026-12-14: `20261209_ITCAIM_final_only PCF_slide1_Scan1.er.qptiff` became
`20261209_ITCAIM_final_only_PCF_slide1_Scan1.er.qptiff`; tags `slide1` ... `slide10`.

## 3. Channel names, one file per slide

```bash
python tools/write_slide_channelnames.py --qptiff-dir $Q
```

Writes `<slide>_channelnames.txt` next to every qptiff (line k = page k). These files are the only source of
channel names. Exit code 1 and a table if the slides do not all have the same page order or marker set:
a different order is fine (each slide reads its own file), a different marker set must be explained.
Run it again when new slides arrive: unchanged files stay as they are.

```bash
head -50 $Q/*_channelnames.txt | less
```

## 4. Slides into settings.yaml

Print the entries (the loop only prints; nothing is written) and paste them under `tissue_extraction: slides:` in
`projects/$P/settings.yaml`. **Edit settings on the workstation (WSL worktree), commit and push there, then
`git pull` in `$WT` on the HPC** before the next job (the HPC only pulls):

```bash
for f in "$Q"/*.qptiff; do printf '    "%s":\n      lower_cutoff: 0.05\n      upper_cutoff: 0.2\n' "$(basename "$f")"; done
```

Also set `tissue_extraction: channels:` (names exactly as in the channel files; DAPI plus a few bright
structural markers). No `regions:` yet. Commit and push on WSL, pull on the HPC:

```bash
git add projects/$P/settings.yaml && git commit -m "$P: slides, tissue channels" && git push   # WSL
git pull                                                                                       # HPC, in $WT
```

## 5. Detection job (all slides, no crops)

```bash
sbatch --output=logs/%x_%j.log tools/hpc/detect_regions.sbatch $P
```

~20 min for ITCAIM (37 channels), 1–2 h for TopGut (101). Not needed if you tuned the cut-offs in notebook 01
in Jupyter instead (faster: the slides are read once, then only the threshold cells re-run). Output in
`$S/01_extract_runs/detect/01_tissue_extract/`: the tissue-finding overview (gamma image,
histogram with the two cut-offs) and per slide `<slide>_region_preview.png` with numbered boxes. Open them in
WinSCP / OnDemand Files.

- Punches without a box or cut in parts: lower `lower_cutoff` (more tissue) or change `upper_cutoff`
  (where touching punches are split). With `normalise: glass` the glass is 0 and the tissue median 1, so the
  same values usually fit every slide.
- Edit `settings.yaml`, run the job again, until the boxes are right.
- Then write the `regions:` per slide from the preview, e.g. `regions: "1-40,!21"` (`!` = leave out:
  specks, duplicated tissue). Commit and push.

## 6. Extraction, one job per slide

`<tag>` = a word that appears as `_<tag>_` in exactly one file name (ITCAIM: `slide1`, TopGut: `TMA3`), or the full file name
without `.qptiff`.

```bash
sbatch --job-name=ex_<tag> --output=logs/%x_%j.log tools/hpc/extract_regions.sbatch $P <tag>
```

All slides at once (the project's own tags; `slide{7..10}` for only the new ones):

```bash
for t in slide{1..10}; do sbatch --job-name=ex_$t --output=logs/%x_%j.log tools/hpc/extract_regions.sbatch $P $t; done
```

~15 min per slide for ITCAIM, ~1.5 h for TopGut. Crops go to the pickup folder `$S/01_tissue_extract_staging/` with
`<slide>_regNNN.tif`, `<slide>_handover.csv` (manifest with sha256), `<slide>_region_map.png`,
`<slide>_region_offsets.csv`, `<slide>_corrupt_tiles.csv` (only if tiles failed). Check:

```bash
sacct -u $USER -S today --format=JobID,JobName%25,State,ExitCode,Elapsed,MaxRSS
grep -h "region TIFFs\|corrupt" logs/ex_*.log
```

The job re-runs the tissue detection from `settings.yaml` before it cuts: the cut-offs there must be the ones
you checked (same values = same boxes = same numbers).

Compare each `<slide>_region_map.png` with the preview of step 5.

## 7. Hand-over to cephfs-2

Dry run first (lists what would be copied, what is already identical, and with `--remove-stale` what would be
removed), then the copy (sha256 checked per file):

```bash
for t in slide{1..10}; do sbatch --job-name=ho_$t --output=logs/%x_%j.log tools/hpc/handover_regions.sbatch $P $t --dry-run --remove-stale; done
tail -n 20 logs/ho_slide*_*.log
for t in slide{1..10}; do sbatch --job-name=ho_$t --output=logs/%x_%j.log tools/hpc/handover_regions.sbatch $P $t --remove-stale; done
```

Crops end in `$Q/01_tissue_extract/`, which every later step reads. Per slide, the hand-over:
copies only what differs (identical files stay), never copies `.stale` files (regions the extraction job no
longer writes; it renames them in the pickup folder), writes a new manifest `<slide>_handover.csv`, and with
`--remove-stale` **deletes** that slide's files in `$Q/01_tissue_extract` that are not in the new set, after
every copy is verified (decided 2026-12-16: old crops are not kept as `.stale` on cephfs-2; re-extracting a
region is fast). Other slides and files not starting with the slide's name are never touched.
`--delete-staging` removes the pickup copy; otherwise scratch purges it after 13 days.

Check, when all `ho_` jobs are done (any project, from `$WT`):

```bash
ls $Q/01_tissue_extract/*_reg*.tif | wc -l
grep -c '_reg[0-9]*\.tif,' $Q/01_tissue_extract/*_handover.csv | awk -F: '{s+=$2} END {print s}'
grep -l -i "error\|warning\|differs" $(for n in $(ls logs/ho_*_*.log | sed 's/_[0-9]*\.log$//' | sort -u); do ls -t ${n}_*.log | head -1; done)
```

The first two numbers must be equal (crops on disk = crops in the manifests); the last line prints nothing
when the newest log of every slide is clean (a WARNING still copies: read it).

**The hand-over does not write `metadata.csv`: step 8 comes right after it.**

## 8. metadata.csv master (right after every hand-over)

```bash
python tools/metadata_sheet.py master --crops $Q/01_tissue_extract --root $R --settings projects/$P/settings.yaml
```

Writes `$R/metadata.csv`: one row per region (`qptiff_file`, `region`, `unique_region`, `tissue_type`,
`seg_model` = `mesmer_v1`, `region_type`), plus `metadata_columns.txt` with the allowed values. Fill
`tissue_type` and `region_type` (`data` / `control` / `excluded`) and any biological columns by hand
(Excel is fine; close it before a tool writes the file). Run the same command after new slides are handed
over: it adds their rows, fills empty `seg_model` cells with `new_rows` of the settings' metadata section, and
never overwrites a filled cell. It stops if a slide was renumbered. Notebook 01's last cell calls the same
function, only with `tissue_extraction: metadata_csv: true` (ITCAIM: `false`, so this command is the one route).
Check a filled file:

```bash
python tools/make_metadata_template.py --check $R/metadata.csv --settings projects/$P/settings.yaml
```

## 9. Segmentation

**Which recipe a region gets.** A version block under `segmentation: versions:` (e.g. `mesmer_v1`) is a
membrane recipe for Mesmer (channels, clip percentiles, weights, global threshold); the Mesmer weights are the
same for all regions. The column `seg_model` in `metadata.csv` names the recipe **per region**. `active:` only
decides what the 02.1 / 02.2 preview shows (and the default for new rows if the metadata section has no
`new_rows`): setting `active: mesmer_v2` alone does not change what the segmentation runs. A name in `seg_model`
must be a version in `settings.yaml` or a trained-model folder in `projects/$P/models/` (not supported yet: it
stops); anything else stops before a region runs.

**Tune first** (interactive): Jupyter via OnDemand, started in `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/ood_spacec`;
open `$WT/projects/$P/02.1_cell_segmentation_Mesmer.ipynb`, cell "Clip and normalize the membrane signal" (it
re-reads `settings.yaml` each time). Swap `segmentation.preview_region`, set `active:` to the recipe to look at,
re-run. A better recipe = a new version (`mesmer_v2`), never an edit of one that was used to segment; then write
its name into `seg_model` of the regions that should get it (backup first, e.g. for all regions:
`cp $R/metadata.csv $R/metadata.csv.bak_$(date +%Y%m%d-%H%M) && sed -i 's/,mesmer_v1,/,mesmer_v2,/' $R/metadata.csv`),
and set `new_rows` / `active:` to it. Edits tried in Jupyter on the HPC: discard them
(`git checkout projects/$P/settings.yaml`) before `git pull`; the final values go via WSL.

**Then the segmentation, one SLURM task per region** (from the project folder: the tool reads
`config.hpc.yaml` there; `list` makes the folder of `--out`, `submit` the logs folder; `lists/` and `logs/` are
ignored by git):

```bash
cd $WT/projects/$P
python $WT/tools/segment_regions.py list --out $WT/lists/seg_todo.txt --out-all $WT/lists/seg_all.txt --todo
python $WT/tools/segment_regions.py submit --region-list $WT/lists/seg_todo.txt --logs $WT/logs/seg --submit
# when the array is finished (squeue -u $USER shows none of its tasks):
python $WT/tools/segment_regions.py status --region-list $WT/lists/seg_all.txt --logs $WT/logs/seg --csv $WT/lists/seg_status.csv
cd $WT
```

`list` prints the seg_model and recipe fingerprint per region and how many are `todo` / `out_of_date`; `0` = nothing
to submit. `status` checks **all** regions (`--out-all`), not only the submitted ones. Alternatives: notebook
02.2, section "Parallel segmentation" (the same runner; on the HPC it prints and, with `SUBMIT = True`, submits
the same array). **Not** the batch cell of 02.1 for a real run on the HPC: it segments one region after the other
on the Jupyter node, whose CPU type may differ from the array's.

`submit` takes partition, node type (cascadelake), 8 threads, 96G, 4 h from `segmentation.slurm`. One CPU type
for the whole project; `status` lists regions not up to date (with the reason) and checks CPU and threads.
Resubmitting is safe: only missing or out-of-date regions run (new crop, other recipe, other `seg_model`).
ITCAIM: 4.3 min, 6.6 GB per region (median); TopGut: ~6 min, ~10 GB. Results: `$S/02_segmentation/`
(`<region>__mesmer_v1_features.csv`, mask PNGs, record `_runner/<region>.done.json`, and since 2026-12-16 the
masks inside it: `04_Mesmer_segmentation_results/masks_...npz`, `overlay_...npz`). A region with 0 cells is a
valid result; mark it `region_type: excluded`. Cells per slide and the smallest regions:

```bash
python - <<'EOF2'
import pandas as pd
d = pd.read_csv("lists/seg_status.csv")
d["cells"] = pd.to_numeric(d["cells"], errors="coerce")
d["slide"] = d["region"].str.extract(r"(slide\d+|TMA\d+)")
print(d.groupby("slide")["cells"].agg(["count", "sum", "median", "min", "max"]).astype(int))
print(d.loc[d["cells"] < 0.2 * d["cells"].median(), ["region", "cells"]].to_string(index=False))
EOF2
```

Masks segmented before 2026-12-16 lie in `$S/04_Mesmer_segmentation_results/` (old layout): move them once,
`mv -T $S/04_Mesmer_segmentation_results $S/02_segmentation/04_Mesmer_segmentation_results`, then `status`.

If `$S` is on scratch (13-day purge), copy to work right after; nothing reads this copy, it is a backup:

```bash
rsync -a $S/02_segmentation $R/segmentation_round1/
```

With `results_path` on work (TopGut since 2026-12-16) there is nothing to copy.

## 10. Preprocessing (03.1) and clustering (04)

In Jupyter (OnDemand), from `$WT/projects/$P/`: run `03.1_preprocessing.ipynb`, then `04_clustering.ipynb`
(Restart & Run All). 03.1 stops if any region is not up to date or if a metadata column used by
`clustering.subset` is empty. Bright cells are flagged (`obs["bright_flag"]`), not deleted. Settings:
`preprocessing:` and `clustering:` in `settings.yaml`. Output on scratch; copy it:

```bash
rsync -a $S/03_preprocessing $S/04_clustering $R/
```

Metadata changed after 03.1: `03.2_update_metadata.ipynb` (dry-run diff, then apply), no rerun of 03.1. If the
changed column is used by `clustering.subset` / `exclude`, rerun 04. For intensity levels use
`layers["asinh"]`, not `X`.

## 11. OME-TIFFs for QuPath annotation (Juliette)

Paths for ITCAIM are in `tools/hpc/annotation_trial_ITCAIM_mainrun.conf`; classes in
`projects/$P/qupath_classes.csv` (mouse lung). One slide at a time:

```bash
export ANNOTATION_TRIAL_CONF=tools/hpc/annotation_trial_ITCAIM_mainrun.conf
bash tools/hpc/annotation_trial.sh prepare  <tag>     # download/, upload/: region map, <tag>_metadata.csv, scripts, README
bash tools/hpc/annotation_trial.sh estimate <tag>     # size vs free space
bash tools/hpc/annotation_trial.sh submit   <tag>     # SLURM array, one OME-TIFF per region
bash tools/hpc/annotation_trial.sh results  <tag>     # every region verified?
bash tools/hpc/annotation_trial.sh copy-uploads <tag> # Juliette's uploads -> work; her filled metadata merged into $R/metadata.csv
```

The download folder is on scratch (13-day purge): download soon after `results` says all verified. Without a
`projects/$P/channel_colors.csv` all channels are white in QuPath. Annotator's how-to:
`docs/qupath_annotation_howto.md` (QuPath 0.7.0).

## 12. When new slides arrive

Steps 2–3 (channel files), 4 (entries in settings), 5 (detection: re-runs all slides with entries), 6–7 for
the new tags only, 8 (master adds their rows), 9 (`list --todo` picks only the new regions; then `status` on
a fresh `--out-all` list of all regions), 10 (03.1 and 04 over everything).

## Where things are

| What | Where |
|---|---|
| qptiffs, channel files, crops | `$Q`, `$Q/01_tissue_extract/` |
| run files of the extraction jobs | `$S/01_extract_runs/<tag>/` (detection: `.../detect/`) |
| pickup folder (before hand-over) | `$S/01_tissue_extract_staging/` |
| metadata master | `$R/metadata.csv` (+ backups `metadata.csv.bak_*`, merge reports) |
| segmentation (masks inside), 03.1, 04 | `$S/02_segmentation`, `$S/03_preprocessing`, `$S/04_clustering` (on scratch: copied to `$R`) |
| job logs, region lists | `$WT/logs/`, `$WT/lists/` (both ignored by git) |
| settings, paths, classes | `$WT/projects/$P/settings.yaml`, `config.hpc.yaml`, `qupath_classes.csv` |
