#!/bin/bash
#SBATCH --job-name=ome
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --output=ome_%A_%a.log
# Region crops -> OME-TIFF for QuPath/Fiji (tools/region_to_ome.py), one array task per region.
# Submit from the worktree root (the worktree goes on PYTHONPATH):
#
#   L=lists/ome_<name>.txt; mkdir -p lists
#   # 1. region list: --regions / --region-list / --slide <stem> ... ; --todo leaves out regions already done
#   python tools/region_to_ome.py $ARGS --slide <stem> [<stem> ...] --write-list $L --todo
#   # 2. size first (cephfs-2 is tight): projected output vs free space
#   python tools/region_to_ome.py $ARGS --region-list $L --estimate
#   # 3. submit; %10 = at most 10 tasks at once
#   sbatch --array=1-$(wc -l < $L)%10 tools/hpc/ome_convert.sbatch $L
#
#   with ARGS="--crops $Q/01_tissue_extract --qptiff-dir $Q --out-root $Q/01_tissue_extract_ome
#              --colors projects/TopGut_PCF_analysis/channel_colors.csv",  Q=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
#
# OUT_ROOT (environment) overrides the output root, e.g. the annotation trial (tools/hpc/annotation_trial.sh
# submits with OUT_ROOT=<trial>/download and --output=<trial>/logs/...). Default: $Q/01_tissue_extract_ome.
# OME_NAMES (environment): channel-name source for region_to_ome.py --names (default check).
# QPTIFF_DIR, CROPS_DIR, COLORS (environment) override the TopGut defaults (another project; COLORS= : none).
# Every task ends with one line "TASK_RESULT <task> <ok|FAILED> <exit code>" (grep the logs for it).
#
# Resubmitting the same list is safe: regions already done (OME-TIFF + verified sidecar) are skipped. To retry
# only failures, write a new list with --todo. Output: $Q/01_tissue_extract_ome/<slide>/<unique_region>.ome.tif + .json;
# + <unique_region>.display.json (QuPath display ranges; regions done before get it when the list is run again);
# the crops in 01_tissue_extract are only read.
set -euo pipefail
list=${1:-}
[ -f "$list" ] || { echo "usage: sbatch --array=1-<n> tools/hpc/ome_convert.sbatch <region list>"; exit 1; }
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || { echo "ERROR: submit as an array (--array=1-<n>)"; exit 1; }
WT=$SLURM_SUBMIT_DIR
Q=${QPTIFF_DIR:-/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff}
CROPS=${CROPS_DIR:-$Q/01_tissue_extract}
OUT_ROOT=${OUT_ROOT:-$Q/01_tissue_extract_ome}
COLORS=${COLORS-$WT/projects/TopGut_PCF_analysis/channel_colors.csv}   # COLORS= (empty): no colour table
COLOR_ARGS=(); [ -n "$COLORS" ] && COLOR_ARGS=(--colors "$COLORS")
OME_NAMES=${OME_NAMES:-check}   # channel names: check (<slide>_channelnames.txt = qptiff, else stop) | qptiff | txt
trap 'rc=$?; echo "TASK_RESULT ${SLURM_ARRAY_TASK_ID} $([ $rc = 0 ] && echo ok || echo FAILED) $rc"' EXIT
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD) $(git -C "$WT" rev-parse --short HEAD)); task $SLURM_ARRAY_TASK_ID of $list; out-root $OUT_ROOT"
python -c "import phenalizer; print('phenalizer from', phenalizer.__file__)"
python "$WT/tools/region_to_ome.py" \
    --crops "$CROPS" --qptiff-dir "$Q" --out-root "$OUT_ROOT" "${COLOR_ARGS[@]}" \
    --names "$OME_NAMES" --region-list "$list" --task-id "$SLURM_ARRAY_TASK_ID" --workers "${SLURM_CPUS_PER_TASK:-4}"
