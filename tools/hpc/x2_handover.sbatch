#!/bin/bash
#SBATCH --job-name=x2_handover
#SBATCH --time=24:00:00
#SBATCH --mem=4G
#SBATCH --output=x2_handover_%x_%j.log
# Hand the checked v2 crops of ONE slide over from scratch (staging) to storage:
#   scratch .../extractor_v2/<TMA>/01_tissue_extract  ->  qptiff/01_tissue_extract (cephfs-2)
# Copy, sha256 check per file, manifest <slide>_handover.csv; stops if old files of this slide are still
# in the final folder (old numbering: same names, other regions) or if space is short.
#   sbatch --job-name=ho_TMA3 tools/hpc/x2_handover.sbatch TMA3 --dry-run           (what would happen)
#   sbatch --job-name=ho_TMA3 tools/hpc/x2_handover.sbatch TMA3                     (copy + verify)
#   sbatch --job-name=ho_TMA3 tools/hpc/x2_handover.sbatch TMA3 --delete-staging    (copy, verify, delete scratch copy)
set -euo pipefail
tma=${1:-}; shift || true
[ -z "$tma" ] && { echo "usage: sbatch --job-name=ho_TMA<n> tools/hpc/x2_handover.sbatch TMA<n> [--dry-run|--delete-staging]"; exit 1; }
WT=$SLURM_SUBMIT_DIR
QPTIFF_DIR=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
STAGE=/data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/extractor_v2/$tma/01_tissue_extract
FINAL=$QPTIFF_DIR/01_tissue_extract
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
shopt -s nullglob
m=( "$QPTIFF_DIR"/*_"$tma"_*.qptiff )
[ "${#m[@]}" -eq 1 ] || { echo "ERROR: ${#m[@]} qptiffs match *_${tma}_*.qptiff in $QPTIFF_DIR"; exit 1; }
stem=$(basename "${m[0]}" .qptiff)
python "$WT/tools/handover_crops.py" --staging "$STAGE" --final "$FINAL" --slide "$stem" "$@"
