#!/bin/bash
#SBATCH --job-name=extract_regions
#SBATCH --time=24:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=2
#SBATCH --output=extract_regions_%x_%j.log
# Detection + extraction of ONE slide with the master notebook 01, unattended. Submit from the worktree root:
#   sbatch --job-name=ex_TMA6 tools/hpc/extract_regions.sbatch <project> TMA6
# <project> = folder name under projects/. The slide: <tag>.qptiff in data_path when <tag> is the full file stem,
# else the one qptiff *_<tag>_*.qptiff. Paths come from projects/<project>/config.hpc.yaml (data_path,
# results_path (old name scratch_path, still read), extract_stage_path); regions and cutoffs from
# projects/<project>/settings.yaml (this slide only).
#
# Crops go to the pickup folder: extract_stage_path from the config if set, else (only a config with the old key)
# <scratch_path>/01_tissue_extract_staging/; results_path without extract_stage_path stops.
# The pickup folder is flat; every file starts with the slide's file stem:
#   <slide>_regNNN.tif, <slide>_handover.csv (manifest: bytes, sha256), <slide>_region_map.png,
#   <slide>_region_offsets.csv, <slide>_corrupt_tiles.csv (only if tiles failed)
# Hand them over to storage afterwards with tools/hpc/handover_regions.sbatch. Scratch is PURGED after 13 days.
# Run files go to <results_path>/01_extract_runs/<tag>/: config.yaml (generated; extract_stage_path = the pickup
# folder), settings.yaml (this slide only), qptiff/ (links to this slide and its own <slide>_channelnames.txt only,
# so other files in data_path are never read), 01_extract_executed.ipynb, plots.
# The job never writes metadata.csv (switched off in its generated settings.yaml): it would read the offsets of all
# slides in the pickup folder. Write it later with notebook 01 against the final folder.
# Region TIFFs of this slide already in the pickup folder are overwritten (a note in the log, no stop).
# ENV_ACTIVATE: the conda activate script (default below; set it empty to keep the environment sbatch inherits).
set -euo pipefail
project=${1:-}; tag=${2:-}
if [ -z "$project" ] || [ -z "$tag" ]; then
    echo "usage: sbatch --job-name=ex_<tag> tools/hpc/extract_regions.sbatch <project> <tag>"; exit 1
fi
WT=$SLURM_SUBMIT_DIR
CONF=$WT/projects/$project/config.hpc.yaml
SETTINGS=$WT/projects/$project/settings.yaml
ENV_ACTIVATE=${ENV_ACTIVATE-/data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate}
if [ -n "$ENV_ACTIVATE" ]; then source "$ENV_ACTIVATE" spacec; fi
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}

[ -f "$CONF" ] || { echo "ERROR: no $CONF"; exit 1; }
[ -f "$SETTINGS" ] || { echo "ERROR: no $SETTINGS"; exit 1; }
# plain yaml read (importing phenalizer.directories would create folders)
eval "$(python - "$CONF" <<'EOF'
import shlex, sys, yaml
c = yaml.safe_load(open(sys.argv[1])) or {}
for k in ("data_path", "results_path", "scratch_path", "extract_stage_path"):
    print(f"{k.upper()}={shlex.quote(str(c.get(k) or ''))}")
EOF
)"
[ -n "$DATA_PATH" ] || { echo "ERROR: no data_path in $CONF"; exit 1; }
# results_path; its old name scratch_path is still read
if [ -n "$RESULTS_PATH" ] && [ -n "$SCRATCH_PATH" ]; then
    echo "[phenalizer] config has results_path and scratch_path (old name): results_path is used"
elif [ -n "$SCRATCH_PATH" ]; then
    echo "[phenalizer] config key scratch_path is now results_path (old name still read)"; RESULTS_PATH=$SCRATCH_PATH
fi
[ -n "$RESULTS_PATH" ] || { echo "ERROR: no scratch_path or results_path in $CONF (the run files go there)"; exit 1; }
if [ -n "$EXTRACT_STAGE_PATH" ]; then STAGE=$EXTRACT_STAGE_PATH
elif [ -n "$SCRATCH_PATH" ]; then STAGE=$SCRATCH_PATH/01_tissue_extract_staging
else echo "ERROR: $CONF: set extract_stage_path (the pickup folder on scratch); results_path is not used for crops"; exit 1
fi
RUN=$RESULTS_PATH/01_extract_runs/$tag

shopt -s nullglob
if [ -f "$DATA_PATH/$tag.qptiff" ]; then m=( "$DATA_PATH/$tag.qptiff" ); else m=( "$DATA_PATH"/*_"$tag"_*.qptiff ); fi
[ "${#m[@]}" -eq 1 ] || { echo "ERROR: ${#m[@]} qptiffs match *_${tag}_*.qptiff in $DATA_PATH: ${m[*]:-}"; exit 1; }
q=${m[0]}; name=$(basename "$q"); stem=${name%.qptiff}
ch=$DATA_PATH/${stem}_channelnames.txt
[ -f "$ch" ] || { echo "ERROR: no $ch (write it with notebook 00 or tools/write_slide_channelnames.py)"; exit 1; }
echo "project: $project"
echo "slide: $q"
echo "pickup folder: $STAGE"
echo "run files: $RUN"
old=( "$STAGE/$stem"_reg*.tif )
if [ "${#old[@]}" -gt 0 ]; then echo "$stem: ${#old[@]} files already there, overwriting"; fi

mkdir -p "$RUN/qptiff" "$STAGE"
find "$RUN/qptiff" -maxdepth 1 -type l -delete   # old links only
ln -s "$q" "$RUN/qptiff/$name"
ln -s "$ch" "$RUN/qptiff/$(basename "$ch")"
# no results_path = local layout under root_path ($RUN): plots stay with the run; crops go to $STAGE
printf 'root_path: %s\ndata_path: %s\nextract_stage_path: %s\n' "$RUN" "$RUN/qptiff" "$STAGE" > "$RUN/config.yaml"
# $RUN/settings.yaml = the project's settings.yaml with only this slide's entry and metadata_csv off; stop if it
# has no regions
python - "$SETTINGS" "$name" "$RUN/settings.yaml" <<'EOF'
import sys, yaml
src, name, out = sys.argv[1:]
d = yaml.safe_load(open(src))
slides = d["tissue_extraction"]["slides"]
if name not in slides:
    sys.exit(f"ERROR: {name} has no entry in {src}")
if not slides[name].get("regions"):
    sys.exit(f"ERROR: {name} has no regions in {src}")
d["tissue_extraction"]["slides"] = {name: slides[name]}
d["tissue_extraction"]["metadata_csv"] = False
with open(out, "w") as f:
    f.write(f"# Generated by tools/hpc/extract_regions.sbatch from {src}, slide {name} only\n")
    yaml.safe_dump(d, f, sort_keys=False, default_flow_style=None)
print(f"settings: {name}: {slides[name]}")
print("metadata.csv: not written by this job (metadata_csv: false in its settings); write it later with notebook 01")
EOF
export PHENALIZER_CONFIG=$RUN/config.yaml PHENALIZER_SETTINGS=$RUN/settings.yaml
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD 2>/dev/null || true) $(git -C "$WT" rev-parse --short HEAD 2>/dev/null || true))"
cd "$RUN"
jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 \
    "$WT/notebooks/01_tissue_extractor.ipynb" --output-dir "$RUN" --output 01_extract_executed.ipynb

out=( "$STAGE/$stem"_reg*.tif )
echo "== $tag: ${#out[@]} region TIFFs in $STAGE"
ct=$STAGE/${stem}_corrupt_tiles.csv
if [ -f "$ct" ]; then echo "corrupt tiles (filled with 0):"; cat "$ct"; else echo "no corrupt tiles"; fi
echo "next: sbatch --job-name=ho_$tag tools/hpc/handover_regions.sbatch $project $tag --dry-run"
