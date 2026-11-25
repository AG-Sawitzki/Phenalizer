#!/bin/bash
#SBATCH --job-name=eos_zero_pages
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=eos_zero_pages_%j.log
# Are the pages with a corrupt tile entirely 0 in the region TIFFs (old extractor, reader: page)?
#   TMA2 page 4 (neighbours 3, 5) and TMA5 page 91 (neighbours 90, 92).
#   sbatch tools/hpc/eos_zero_pages.sbatch      (from the worktree root)
# Output: $OUT_DIR/zero_pages_<TMA>.csv; the log lists every region (ALL_ZERO = page lost).
source "$SLURM_SUBMIT_DIR/tools/hpc/eos_env.sh"   # submit from the worktree root
cd "$WT"
for spec in "TMA2 3 4 5" "TMA5 90 91 92"; do
    set -- $spec; tma=$1; shift
    q=$(qptiff_of "$tma") || exit 1
    stem=$(basename "$q" .qptiff)
    echo "== $tma ($stem)"
    python tools/check_region_pages.py "$EXTRACT_DIR"/"$stem"_reg*.tif --pages "$@" --out "$OUT_DIR/zero_pages_$tma.csv"
done
