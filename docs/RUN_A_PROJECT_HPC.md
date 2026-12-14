# Run a PhenoCycler project on the HPC, from a folder of qptiffs

Written 2026-12-14 for the **ITCAIM main run** (`projects/ITCAIM_mainrun`). Every command is the one used for
TopGut (December 2026). For another project, change the five variables in step 0 and the project name.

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

`$Q` = qptiffs (data_path), `$R` = results to keep (root_path), `$S` = fast, temporary (scratch_path).
The same paths are in `projects/$P/config.hpc.yaml`; the jobs read them from there.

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

~1–2 h. Output in `$S/01_extract_runs/detect/01_tissue_extract/`: the tissue-finding overview (gamma image,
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

All slides at once (replace the tags):

```bash
for t in slide1 slide2 slide3 slide4 slide5 slide6; do sbatch --job-name=ex_$t --output=logs/%x_%j.log tools/hpc/extract_regions.sbatch $P $t; done
```

~1.5 h per slide. Crops go to the pickup folder `$S/01_tissue_extract_staging/` with
`<slide>_regNNN.tif`, `<slide>_handover.csv` (manifest with sha256), `<slide>_region_map.png`,
`<slide>_region_offsets.csv`, `<slide>_corrupt_tiles.csv` (only if tiles failed). Check:

```bash
sacct -u $USER -S today --format=JobID,JobName%25,State,ExitCode,Elapsed,MaxRSS
grep -h "region TIFFs\|corrupt" logs/ex_*.log
```

Compare each `<slide>_region_map.png` with the preview of step 5.

## 7. Hand-over to cephfs-2

Per slide, dry run first, then the copy (sha256 checked per file):

```bash
sbatch --job-name=ho_<tag> --output=logs/%x_%j.log tools/hpc/handover_regions.sbatch $P <tag> --dry-run
sbatch --job-name=ho_<tag> --output=logs/%x_%j.log tools/hpc/handover_regions.sbatch $P <tag>
```

Crops end in `$Q/01_tissue_extract/`, which every later step reads. Re-extracting a slide later: add
`--remove-stale` (deletes that slide's old crops whose numbers no longer exist, after the copy is verified).
`--delete-staging` removes the pickup copy; otherwise scratch purges it after 13 days.

## 8. metadata.csv master

```bash
python tools/metadata_sheet.py master --crops $Q/01_tissue_extract --root $R --settings projects/$P/settings.yaml
```

Writes `$R/metadata.csv`: one row per region (`qptiff_file`, `region`, `unique_region`, `tissue_type`,
`seg_model` = `mesmer_v1`, `region_type`), plus `metadata_columns.txt` with the allowed values. Fill
`tissue_type` and `region_type` (`data` / `control` / `excluded`) and any biological columns by hand
(Excel is fine; close it before a tool writes the file). Run the same command after new slides are handed
over: it adds their rows and never overwrites a filled cell. It stops if a slide was renumbered.
Check a filled file:

```bash
python tools/make_metadata_template.py --check $R/metadata.csv --settings projects/$P/settings.yaml
```

## 9. Segmentation

**Tune first** (interactive): Jupyter via OnDemand, started in `/data/cephfs-1/work/projects/sawitzki-topgut-pcf/ood_spacec`;
open `$WT/projects/$P/02.1_cell_segmentation_Mesmer.ipynb`. Set `segmentation.preview_region` and the membrane
markers of `mesmer_v1` in `settings.yaml` until the preview looks right on a typical region, then commit.
A later change = a new version (`mesmer_v2`) + `active:`, never an edit of an old one.

**Then the whole project, one SLURM task per region:**

```bash
cd projects/$P
mkdir -p ../../lists ../../logs/seg
python ../../tools/segment_regions.py list --out $PWD/../../lists/seg_todo.txt --out-all $PWD/../../lists/seg_all.txt --todo
python ../../tools/segment_regions.py submit --region-list $PWD/../../lists/seg_todo.txt --logs $PWD/../../logs/seg --submit
python ../../tools/segment_regions.py status --region-list $PWD/../../lists/seg_all.txt --logs $PWD/../../logs/seg
cd $WT
```

`submit` takes partition, node type (cascadelake), 8 threads, 96G, 4 h from `segmentation.slurm`. One CPU type
for the whole project; `status` lists regions not up to date (with the reason) and checks CPU and threads.
Resubmitting is safe: only missing or out-of-date regions run (new crop, other recipe, other `seg_model`).
TopGut: ~6 min, ~9 GB per region. Results: `$S/02_segmentation/` (`<region>__mesmer_v1_features.csv`,
`masks_...npz`, `overlay_...npz`, record `_runner/<region>.done.json`). A region with 0 cells is a valid
result; mark it `region_type: excluded`.

Copy to work right after (scratch purge):

```bash
rsync -a $S/02_segmentation $S/04_Mesmer_segmentation_results $R/segmentation_round1/
```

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
| segmentation, 03.1, 04 | `$S/02_segmentation`, `$S/03_preprocessing`, `$S/04_clustering` → copied to `$R` |
| job logs | `$WT/logs/` |
| settings, paths, classes | `$WT/projects/$P/settings.yaml`, `config.hpc.yaml`, `qupath_classes.csv` |
