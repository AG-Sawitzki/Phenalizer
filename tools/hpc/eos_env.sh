# Shared settings for the eosinophil jobs on the HPC (sourced by the .sbatch files).
# Code from the worktree (topgut/eosinophil), not the editable install of the main checkout.
WT=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer_eos
QPTIFF_DIR=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
EXTRACT_DIR=$QPTIFF_DIR/01_tissue_extract
OUT_DIR=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/eosinophil_scan_v1   # work, not scratch (13-day purge)
mkdir -p "$OUT_DIR"
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}

# spacec environment (adjust if your login activates it differently)
source ~/.bashrc
if command -v micromamba >/dev/null 2>&1; then
    eval "$(micromamba shell hook -s bash)"; micromamba activate spacec
else
    conda activate spacec
fi

# qptiff of a TMA tag, e.g. qptiff_of TMA2
qptiff_of() { ls "$QPTIFF_DIR"/*_"$1"_*.qptiff 2>/dev/null | head -1; }
