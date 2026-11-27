#!/bin/bash
#SBATCH --job-name=x2_compare
#SBATCH --time=08:00:00
#SBATCH --mem=16G
#SBATCH --output=x2_compare_%x_%j.log
# Compare the v2 crops of one slide (scratch) with the old crops (qptiff/01_tissue_extract), matched by
# slide position. Reads only. Expected: identical, except TMA5 page 91 (old: all 0) and regions that
# had no old crop (TMA10: only 6 old crops).
#   sbatch --job-name=cmp_TMA3 tools/hpc/x2_compare.sbatch TMA3      (submit from the worktree root)
#   sbatch --job-name=cmp_TMA2 tools/hpc/x2_compare.sbatch TMA2 --old-padding 1   (TMA2: old crops from WSL, padding 1)
# Output: $RUN/compare_old_new.csv (and the log)
set -euo pipefail
tma=${1:-}; shift || true
[ -z "$tma" ] && { echo "usage: sbatch --job-name=cmp_TMA<n> tools/hpc/x2_compare.sbatch TMA<n>"; exit 1; }
WT=$SLURM_SUBMIT_DIR
RUN=/data/cephfs-1/scratch/projects/sawitzki-topgut-pcf/extractor_v2/$tma
OLD_DIR=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff/01_tissue_extract
OLD_OFF=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/eosinophil_scan_v1/$tma/region_map/region_offsets.csv
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
shopt -s nullglob
new_off=( "$RUN"/01_tissue_extract/*_region_offsets.csv )
[ "${#new_off[@]}" -eq 1 ] || { echo "ERROR: ${#new_off[@]} region_offsets.csv in $RUN/01_tissue_extract"; exit 1; }
[ -f "$OLD_OFF" ] || { echo "ERROR: no old offsets $OLD_OFF"; exit 1; }
python "$WT/tools/compare_extractions.py" --new-dir "$RUN/01_tissue_extract" --new-offsets "${new_off[0]}" \
    --old-dir "$OLD_DIR" --old-offsets "$OLD_OFF" --out "$RUN/compare_old_new.csv" "$@" || true
