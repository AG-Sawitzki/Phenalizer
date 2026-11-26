#!/bin/bash
#SBATCH --job-name=x2_detect
#SBATCH --time=12:00:00
#SBATCH --mem=96G   # 64G was the exact peak of the first run (float64 copy of a slide in downscale_local_mean)
#SBATCH --cpus-per-task=2
#SBATCH --output=x2_detect_%j.log
# Extractor v2, pass 1: tissue finding + region detection of all TopGut slides, NO extraction
# (settings without `regions`). Runs the master notebook 01 unattended.
#   sbatch tools/hpc/x2_detect.sbatch          (submit from the worktree root, branch feature/extractor-v2)
# Everything goes to $RUN (cephfs-1); the old crops in qptiff/01_tissue_extract are not touched:
#   $RUN/01_tissue_extract/   tissue-find overview, region-number plot, labels
#   $RUN/01_detect_executed.ipynb   the executed notebook (cutoff and summary tables)
# Check the region-number plot, then add `regions:` per slide in $RUN/settings.yaml for pass 2.
set -euo pipefail
WT=$SLURM_SUBMIT_DIR
RUN=/data/cephfs-1/work/projects/sawitzki-topgut-pcf/extractor_v2_run
QPTIFF_DIR=/data/cephfs-2/unmirrored/projects/sawitzki-topgut-pcf/qptiff
source /data/cephfs-1/work/projects/sawitzki-topgut-pcf/miniforge3/bin/activate spacec
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}

mkdir -p "$RUN"
# config without scratch_path = local layout: all outputs under root_path ($RUN), qptiffs only read
if [ ! -f "$RUN/config.yaml" ]; then
    printf 'root_path: %s\ndata_path: %s\n' "$RUN" "$QPTIFF_DIR" > "$RUN/config.yaml"
fi
if [ ! -f "$RUN/settings.yaml" ]; then
    cp "$WT/projects/TopGut_PCF_analysis/settings.draft.yaml" "$RUN/settings.yaml"
fi
if grep -qE '^\s+regions:' "$RUN/settings.yaml"; then
    echo "ERROR: $RUN/settings.yaml has regions: entries; this job is for detection only"; exit 1
fi
[ -f "$QPTIFF_DIR/channelnames.txt" ] || { echo "ERROR: no channelnames.txt in $QPTIFF_DIR"; exit 1; }
export PHENALIZER_CONFIG=$RUN/config.yaml PHENALIZER_SETTINGS=$RUN/settings.yaml
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD) $(git -C "$WT" rev-parse --short HEAD))"
cd "$RUN"
jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 \
    "$WT/notebooks/01_tissue_extractor.ipynb" --output-dir "$RUN" --output 01_detect_executed.ipynb
ls -la "$RUN/01_tissue_extract"
