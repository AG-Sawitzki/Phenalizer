#!/bin/bash
#SBATCH --job-name=eos_scan
#SBATCH --time=06:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=eos_scan_%x_%j.log
# Eosinophil scan of all regions of one TMA (run eos_region_maps.sbatch first for the GeoJSON offsets).
#   sbatch --job-name=eos_TMA3 tools/hpc/eos_scan_tma.sbatch TMA3 [--masks <dir>]
# Resubmitting resumes (regions with a candidates.csv are skipped).
# Output: $OUT_DIR/<TMA>/  (<region>_candidates.csv/.geojson, _controls.csv, _overview.png, _gallery.png, summary.csv)
source "$SLURM_SUBMIT_DIR/tools/hpc/eos_env.sh"   # submit from the worktree root
tma=$1; shift
[ -z "$tma" ] && { echo "usage: sbatch eos_scan_tma.sbatch TMA<n> [extra scan options]"; exit 1; }
q=$(qptiff_of "$tma") || exit 1
stem=$(basename "$q" .qptiff)
ls "$EXTRACT_DIR"/"$stem"_reg*.tif >/dev/null 2>&1 || { echo "ERROR: no region TIFFs ${stem}_reg*.tif in $EXTRACT_DIR"; exit 1; }
cd "$WT"
off="$OUT_DIR/$tma/region_map/region_offsets.csv"
python tools/eosinophil_scan.py "$EXTRACT_DIR"/"$stem"_reg*.tif --out "$OUT_DIR/$tma" --skip-existing \
    $( [ -f "$off" ] && echo --offsets "$off" ) "$@"
