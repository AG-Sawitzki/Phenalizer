#!/bin/bash
#SBATCH --job-name=eos_tiles
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --output=eos_tiles_%j.log
# Which tiles fail to decode: TMA2 page 4 (fails on the HPC, clean on the WSL copy) and TMA5 page 91.
#   sbatch tools/hpc/eos_tile_check.sbatch
source "$SLURM_SUBMIT_DIR/tools/hpc/eos_env.sh"   # submit from the worktree root
cd "$WT"
python -c "import imagecodecs, tifffile; print('imagecodecs', imagecodecs.__version__, 'tifffile', tifffile.__version__)"
for spec in "TMA2 3 4 5" "TMA5 90 91"; do
    set -- $spec; tma=$1; shift; q=$(qptiff_of "$tma")
    echo "== $tma: $q, $(stat -c %s "$q") bytes"   # WSL copy: TMA2 336896078511, TMA5 350547363283
    python tools/check_qptiff_tiles.py "$q" --pages "$@" --out "$OUT_DIR/tile_check_$tma.csv"
done
