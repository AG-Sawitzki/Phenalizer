#!/bin/bash
#SBATCH --job-name=seg
#SBATCH --time=08:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8
#SBATCH --output=seg_%A_%a.log
# Segmentation, one array task per region (tools/segment_regions.py; notebook 02.2 prints/submits this). Submit from
# the worktree root; PROJECT = the project folder (config.hpc.yaml + settings.yaml; the Mesmer model in the config's
# mesmer_model_dir, else models/Mesmer_model there).
#
#   P=$PWD/projects/TopGut_PCF_analysis; L=$PWD/lists/seg_<name>.txt; mkdir -p lists logs/seg
#   (cd $P && python ../../tools/segment_regions.py list --out $L --todo [--slides TMA2 TMA5])
#   (cd $P && python ../../tools/segment_regions.py submit --region-list $L --logs $PWD/logs/seg)   # prints sbatch ...
#   (cd $P && python ../../tools/segment_regions.py status --region-list $L --logs $PWD/logs/seg)
#
# submit takes partition / constraint / threads / mem / time from settings.yaml segmentation.slurm (absent: the
# #SBATCH values above). THREADS (exported by submit) = OMP_NUM_THREADS = TF intra-op threads; else the CPUs SLURM
# gave the task. Mesmer's time, and possibly its last digits, depend on the CPU: status checks one CPU model and one
# thread count over the array. PROJECT_CONFIG / PROJECT_SETTINGS: another config / settings file (a test run).
# Every task ends with "TASK_RESULT <task> <ok|FAILED> <exit code>". Resubmitting the same list is safe: regions up
# to date are skipped.
set -euo pipefail
list=${1:-}
[ -f "$list" ] || { echo "usage: sbatch --array=1-<n> --export=ALL,PROJECT=<project dir> tools/hpc/segment.sbatch <region list>"; exit 1; }
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || { echo "ERROR: submit as an array (--array=1-<n>)"; exit 1; }
[ -n "${PROJECT:-}" ] || { echo "ERROR: --export=ALL,PROJECT=<project dir>"; exit 1; }
WT=$SLURM_SUBMIT_DIR
list=$(cd "$(dirname "$list")" && pwd)/$(basename "$list")
cd "$WT"; cd "$PROJECT"
trap 'rc=$?; echo "TASK_RESULT ${SLURM_ARRAY_TASK_ID} $([ $rc = 0 ] && echo ok || echo FAILED) $rc"' EXIT
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}
[ -n "${PROJECT_CONFIG:-}" ] && export PHENALIZER_CONFIG=$PROJECT_CONFIG
[ -n "${PROJECT_SETTINGS:-}" ] && export PHENALIZER_SETTINGS=$PROJECT_SETTINGS
# Mesmer/TensorFlow threads, set explicitly: THREADS (segmentation.slurm threads) or the CPUs SLURM gave this task
T=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
export OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T TF_NUM_INTRAOP_THREADS=$T TF_NUM_INTEROP_THREADS=2
echo "threads: OMP_NUM_THREADS=$OMP_NUM_THREADS TF_NUM_INTRAOP_THREADS=$TF_NUM_INTRAOP_THREADS TF_NUM_INTEROP_THREADS=$TF_NUM_INTEROP_THREADS (SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-})"
# Mesmer model: mesmer_model_dir of the config, else models/ in the project folder (compute nodes cannot download it)
python -c "from phenalizer import directories as d, segmentation as s; print('Mesmer model folder', s.check_mesmer_model(d.mesmer_model_dir))" || exit 1
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD) $(git -C "$WT" rev-parse --short HEAD)); project $PWD; host $(hostname); $(lscpu | grep -m1 'Model name' | sed 's/  */ /g')"
python -c "import phenalizer; print('phenalizer from', phenalizer.__file__)"
python "$WT/tools/segment_regions.py" run --region-list "$list" --task-id "$SLURM_ARRAY_TASK_ID"
