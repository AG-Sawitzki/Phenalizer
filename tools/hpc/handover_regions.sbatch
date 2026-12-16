#!/bin/bash
#SBATCH --job-name=handover_regions
#SBATCH --time=24:00:00
#SBATCH --mem=4G
#SBATCH --output=handover_regions_%x_%j.log
# Hand the checked crops of ONE slide over from the pickup folder (staging) to storage. Submit from the worktree root:
#   sbatch --job-name=ho_TMA6 tools/hpc/handover_regions.sbatch <project> TMA6 --dry-run          (what would happen)
#   sbatch --job-name=ho_TMA6 tools/hpc/handover_regions.sbatch <project> TMA6                    (copy + verify)
#   sbatch --job-name=ho_TMA6 tools/hpc/handover_regions.sbatch <project> TMA6 --delete-staging   (copy, verify, delete pickup copy)
#   ... --remove-stale    also delete this slide's files in the final folder that are not in the pickup folder (old
#                         crops whose numbers the new extraction does not have), after the copy is verified;
#                         with --dry-run: list them as "would remove"
#   ... [--staging DIR]   take the crops from DIR instead of the pickup folder
# <project> = folder name under projects/; the slide is found as in extract_regions.sbatch (<tag>.qptiff or the one
# *_<tag>_*.qptiff in data_path). Paths from projects/<project>/config.hpc.yaml:
#   pickup folder = extract_stage_path if set, else (only a config with the old key)
#                   <scratch_path>/01_tissue_extract_staging;
#                   results_path without extract_stage_path stops (unless --staging is given)
#   final folder  = the one the notebooks read: data_path/01_tissue_extract (root_path/01_tissue_extract if the
#                   config has no results_path / scratch_path)
# The copy is tools/handover_crops.py: sha256 check per file (also against the pickup manifest <slide>_handover.csv
# of notebook 01, when there; a difference is a WARNING), new manifest <slide>_handover.csv in the final folder.
# Files of this slide already in the final folder with other content are listed and overwritten; files of this
# slide not in the pickup folder are listed and kept (deleted with --remove-stale); stops only if space is short.
# ENV_ACTIVATE: the conda activate script (default below; set it empty to keep the environment sbatch inherits).
set -euo pipefail
project=${1:-}; tag=${2:-}
if [ -z "$project" ] || [ -z "$tag" ]; then
    echo "usage: sbatch --job-name=ho_<tag> tools/hpc/handover_regions.sbatch <project> <tag> [--dry-run|--delete-staging] [--remove-stale] [--staging DIR]"; exit 1
fi
shift 2
STAGE_ARG=; pass=()
while [ $# -gt 0 ]; do
    case "$1" in
        --staging) [ $# -ge 2 ] || { echo "ERROR: --staging needs a folder"; exit 1; }; STAGE_ARG=$2; shift 2 ;;
        *) pass+=( "$1" ); shift ;;
    esac
done
WT=$SLURM_SUBMIT_DIR
CONF=$WT/projects/$project/config.hpc.yaml
ENV_ACTIVATE=${ENV_ACTIVATE-/data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate}
if [ -n "$ENV_ACTIVATE" ]; then source "$ENV_ACTIVATE" spacec; fi

[ -f "$CONF" ] || { echo "ERROR: no $CONF"; exit 1; }
# plain yaml read (importing phenalizer.directories would create folders)
eval "$(python - "$CONF" <<'EOF'
import shlex, sys, yaml
c = yaml.safe_load(open(sys.argv[1])) or {}
for k in ("root_path", "data_path", "results_path", "scratch_path", "extract_stage_path"):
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
if [ -n "$STAGE_ARG" ]; then STAGE=$STAGE_ARG
elif [ -n "$EXTRACT_STAGE_PATH" ]; then STAGE=$EXTRACT_STAGE_PATH
elif [ -n "$SCRATCH_PATH" ]; then STAGE=$SCRATCH_PATH/01_tissue_extract_staging
elif [ -n "$RESULTS_PATH" ]; then echo "ERROR: $CONF: set extract_stage_path (the pickup folder on scratch); results_path is not used for crops"; exit 1
else echo "ERROR: $CONF has neither extract_stage_path nor scratch_path: give --staging DIR"; exit 1
fi
if [ -n "$RESULTS_PATH" ]; then FINAL=$DATA_PATH/01_tissue_extract; else FINAL=$ROOT_PATH/01_tissue_extract; fi

shopt -s nullglob
if [ -f "$DATA_PATH/$tag.qptiff" ]; then m=( "$DATA_PATH/$tag.qptiff" ); else m=( "$DATA_PATH"/*_"$tag"_*.qptiff ); fi
[ "${#m[@]}" -eq 1 ] || { echo "ERROR: ${#m[@]} qptiffs match *_${tag}_*.qptiff in $DATA_PATH: ${m[*]:-}"; exit 1; }
stem=$(basename "${m[0]}" .qptiff)
echo "project: $project"
echo "slide: $stem"
echo "pickup folder: $STAGE"
echo "final folder: $FINAL"
python "$WT/tools/handover_crops.py" --staging "$STAGE" --final "$FINAL" --slide "$stem" ${pass[@]+"${pass[@]}"}
