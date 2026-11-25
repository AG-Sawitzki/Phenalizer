# Shared settings for the eosinophil jobs on the HPC (sourced by the .sbatch files).
# Code from the worktree (topgut/eosinophil), not the editable install of the main checkout.
WT=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/Phenalizer_eos
QPTIFF_DIR=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
EXTRACT_DIR=$QPTIFF_DIR/01_tissue_extract
OUT_DIR=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/eosinophil_scan_v1   # work, not scratch (13-day purge)
mkdir -p "$OUT_DIR"
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}

# spacec environment
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec

# qptiff of a TMA tag, e.g.  q=$(qptiff_of TMA2) || exit 1
# Prints an error and returns 1 when no file or more than one file matches *_TMA<n>_*.qptiff.
qptiff_of() {
    local m=( "$QPTIFF_DIR"/*_"$1"_*.qptiff )
    if [ ! -e "${m[0]}" ]; then
        echo "ERROR: no qptiff for $1 in $QPTIFF_DIR (pattern *_$1_*.qptiff)" >&2; return 1
    fi
    if [ "${#m[@]}" -gt 1 ]; then
        echo "ERROR: ${#m[@]} qptiffs match $1: ${m[*]}" >&2; return 1
    fi
    echo "${m[0]}"
}
