#!/bin/bash
#SBATCH --job-name=seg
#SBATCH --time=08:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8
#SBATCH --output=seg_%A_%a.log
# Notebook 02.1 (Mesmer), one array task per region (tools/segment_regions.py). Submit from the worktree root;
# PROJECT = the project folder (its config.hpc.yaml + settings.yaml, models/Mesmer_model), relative or absolute.
#
#   P=projects/TopGut_PCF_analysis; L=lists/seg_<name>.txt; mkdir -p lists logs/seg
#   (cd $P && python ../../tools/segment_regions.py list --out ../../$L --todo [--slides TMA2 TMA5])
#   sbatch --array=1-$(wc -l < $L)%20 --output=logs/seg/seg_%A_%a.log --export=ALL,PROJECT=$P \
#          [--constraint=<node feature>] tools/hpc/segment.sbatch $L
#   (cd $P && python ../../tools/segment_regions.py status --region-list ../../$L --logs ../../logs/seg)
#
# PROJECT_CONFIG / PROJECT_SETTINGS (environment): other config / settings file than the project's (a test run).
# Pin one node type with --constraint (see `sinfo -o "%N %f %c %m"`): Mesmer's time per region depends on the CPU.
# Every task ends with "TASK_RESULT <task> <ok|FAILED> <exit code>". Resubmitting the same list is safe: regions
# already done (with this segmentation version) are skipped; a new list with --todo has only the rest.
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
# Mesmer/TensorFlow threads = the CPUs SLURM gave this task
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} TF_NUM_INTRAOP_THREADS=${SLURM_CPUS_PER_TASK:-8} TF_NUM_INTEROP_THREADS=2
[ -d models/Mesmer_model ] || { echo "ERROR: $PWD/models/Mesmer_model missing (copy projects/test_run/models; compute nodes cannot download it)"; exit 1; }
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD) $(git -C "$WT" rev-parse --short HEAD)); project $PWD; host $(hostname); $(lscpu | grep -m1 'Model name' | sed 's/  */ /g')"
python -c "import phenalizer; print('phenalizer from', phenalizer.__file__)"
python "$WT/tools/segment_regions.py" run --region-list "$list" --task-id "$SLURM_ARRAY_TASK_ID"
