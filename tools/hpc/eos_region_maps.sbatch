#!/bin/bash
#SBATCH --job-name=eos_region_maps
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=eos_region_maps_%j.log
# Region map (positions + flags) for every TopGut qptiff that has region TIFFs.
#   sbatch tools/hpc/eos_region_maps.sbatch            (from the worktree)
# Output: $OUT_DIR/<TMA>/region_map/region_offsets.csv, region_map.png
source "$SLURM_SUBMIT_DIR/tools/hpc/eos_env.sh"   # submit from the worktree root
cd "$WT"
for q in "$QPTIFF_DIR"/*.qptiff; do
    tma=$(basename "$q" | grep -o 'TMA[0-9]*' | head -1)
    stem=$(basename "$q" .qptiff)
    n=$(ls "$EXTRACT_DIR"/"$stem"_reg*.tif 2>/dev/null | wc -l)
    echo "== $tma ($stem): $n region TIFFs"
    [ "$n" -eq 0 ] && continue
    python tools/check_region_map.py "$q" "$EXTRACT_DIR" --pattern "${stem}_reg" --out "$OUT_DIR/$tma/region_map" \
        || echo "   FAILED: $tma"
done
