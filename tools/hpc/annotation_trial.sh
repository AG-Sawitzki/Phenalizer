#!/bin/bash
# QuPath annotation trial on the HPC, one TMA at a time. Run from the worktree root on a login node:
#
#   bash tools/hpc/annotation_trial.sh metadata              create/extend $PROJECT_ROOT/metadata.csv (= end of notebook 01)
#   bash tools/hpc/annotation_trial.sh prepare  TMA5         download/ upload/ lists/: map, TMA5_metadata.csv, scripts, README
#   bash tools/hpc/annotation_trial.sh estimate TMA5         size and free space before converting
#   bash tools/hpc/annotation_trial.sh submit   TMA5         SLURM array, one task per region not done yet
#   bash tools/hpc/annotation_trial.sh results  TMA5         task results from the logs + every region verified?
#   bash tools/hpc/annotation_trial.sh copy-uploads TMA5     upload/ -> $ARCHIVE_BASE/TMA5/ (never deletes); then a
#                                                            filled upload/TMA5_metadata.csv is checked and merged
#                                                            into $PROJECT_ROOT/metadata.csv (backup + report)
#
# Paths: tools/hpc/annotation_trial.conf (the only place). Trial folder: $TRIAL_BASE/<TMA>/.
# Settings (metadata section: columns, allowed values, seg_model): $SETTINGS from the conf, else
# projects/$PROJECT/settings.yaml, else its settings.draft.yaml; metadata, prepare and copy-uploads use it.
set -euo pipefail
WT=$(cd "$(dirname "$0")/../.." && pwd)
# ANNOTATION_TRIAL_CONF: another conf file (for a test outside the HPC); default the one next to this script
source "${ANNOTATION_TRIAL_CONF:-$WT/tools/hpc/annotation_trial.conf}"
cmd=${1:-}; tma=${2:-}
[ -n "$cmd" ] || { sed -n 2,15p "$0"; exit 1; }
if [ "$cmd" != metadata ]; then
    [[ "$tma" =~ ^[A-Za-z0-9-]+$ ]] || { echo "ERROR: give the slide tag (the slide whose name contains _<tag>_), e.g. TMA5"; exit 1; }
    TRIAL=$TRIAL_BASE/$tma
fi
if [ -n "${ENV_ACTIVATE:-}" ]; then set +u; source "$ENV_ACTIVATE" spacec; set -u; fi
export PYTHONPATH=$WT${PYTHONPATH:+:$PYTHONPATH}
PROJECT=${PROJECT:-TopGut_PCF_analysis}; ANNOTATOR=${ANNOTATOR:-}; PROJECT_ROOT=${PROJECT_ROOT:-${TOPGUT_ROOT:-}}
if [ -z "${SETTINGS:-}" ]; then
    for f in "$WT/projects/$PROJECT/settings.yaml" "$WT/projects/$PROJECT/settings.draft.yaml"; do
        [ -f "$f" ] && { SETTINGS=$f; break; }
    done
fi
SETTINGS_ARGS=(); [ -n "${SETTINGS:-}" ] && SETTINGS_ARGS=(--settings "$SETTINGS")
COLORS=$WT/projects/$PROJECT/channel_colors.csv
COLOR_ARGS=(); [ -f "$COLORS" ] && COLOR_ARGS=(--colors "$COLORS")
echo "worktree $WT ($(git -C "$WT" rev-parse --abbrev-ref HEAD) $(git -C "$WT" rev-parse --short HEAD)); phenalizer from $(python -c 'import phenalizer,os;print(os.path.dirname(phenalizer.__file__))')"
PREP=(python "$WT/tools/prepare_annotation_trial.py")
COMMON=(--tma "$tma" --crops "$CROPS_DIR" --qptiff-dir "$QPTIFF_DIR" --trial "${TRIAL:-}" --archive "$ARCHIVE_BASE/${tma:-}"
        --project "$PROJECT" --annotator "$ANNOTATOR")
OME=(python "$WT/tools/region_to_ome.py" --crops "$CROPS_DIR" --qptiff-dir "$QPTIFF_DIR" --out-root "${TRIAL:-}/download"
     "${COLOR_ARGS[@]}" --names "$OME_NAMES")

case $cmd in
metadata)
    [ -n "$PROJECT_ROOT" ] || { echo "ERROR: PROJECT_ROOT not set in the conf"; exit 1; }
    echo "settings: ${SETTINGS:-(none: no metadata checks)}"
    python "$WT/tools/metadata_sheet.py" master --crops "$CROPS_DIR" --root "$PROJECT_ROOT" "${SETTINGS_ARGS[@]}" ;;
prepare)
    [ -n "$PROJECT_ROOT" ] || { echo "ERROR: PROJECT_ROOT not set in the conf"; exit 1; }
    "${PREP[@]}" prepare "${COMMON[@]}" --master "$PROJECT_ROOT/metadata.csv" ;;
estimate)
    "${OME[@]}" --region-list "$TRIAL/lists/ome_$tma.txt" --estimate ;;
submit)
    L=$TRIAL/lists/ome_${tma}_todo.txt
    "${OME[@]}" --region-list "$TRIAL/lists/ome_$tma.txt" --write-list "$L" --todo
    n=$(wc -l < "$L")
    [ "$n" -gt 0 ] || { echo "nothing to do: every region is done"; exit 0; }
    mkdir -p "$TRIAL/logs"
    cd "$WT"   # SLURM_SUBMIT_DIR = worktree (the sbatch puts it on PYTHONPATH)
    sbatch --export=ALL,OUT_ROOT="$TRIAL/download",OME_NAMES="$OME_NAMES",QPTIFF_DIR="$QPTIFF_DIR",CROPS_DIR="$CROPS_DIR",COLORS="$([ -f "$COLORS" ] && echo "$COLORS")" --job-name="ome_$tma" \
        --output="$TRIAL/logs/ome_%A_%a.log" --array=1-"$n"%10 tools/hpc/ome_convert.sbatch "$L" ;;
results)
    shopt -s nullglob; logs=("$TRIAL"/logs/ome_*.log)
    if [ "${#logs[@]}" -gt 0 ]; then
        job=$(printf '%s\n' "${logs[@]##*/}" | sed -E 's/^ome_([0-9]+)_.*/\1/' | sort -n | tail -1)
        logs=("$TRIAL"/logs/ome_"$job"_*.log)
        echo "newest job $job: ${#logs[@]} task logs in $TRIAL/logs"
        echo "ok: $(grep -h '^TASK_RESULT .* ok ' "${logs[@]}" | wc -l)   FAILED: $(grep -h '^TASK_RESULT .* FAILED ' "${logs[@]}" | wc -l)   no result line (running, killed, time-out, out of memory): $(grep -L '^TASK_RESULT' "${logs[@]}" | wc -l)"
        for f in $(grep -l '^TASK_RESULT .* FAILED \|^ERROR\|Traceback\|CANCELLED\|oom-kill\|Out Of Memory\|OUT_OF_MEMORY' "${logs[@]}" || true); do
            echo "== $f"; grep -h '^ERROR\|Error\|CANCELLED\|oom-kill\|Out Of Memory\|TASK_RESULT' "$f" | tail -5
        done
        for f in $(grep -L '^TASK_RESULT' "${logs[@]}" || true); do echo "== $f (no result line):"; tail -3 "$f"; done
    else
        echo "no task logs in $TRIAL/logs"
    fi
    "${PREP[@]}" status "${COMMON[@]}" ;;
copy-uploads)
    DEST=$ARCHIVE_BASE/$tma
    mkdir -p "$DEST"
    # never deletes; --checksum: a changed file is copied even with the same size and time; the version it
    # replaces is kept under _replaced/<date-time>/
    stamp=$(date +%Y%m%d-%H%M%S)
    rsync -a --checksum --itemize-changes --backup --backup-dir="$DEST/_replaced/$stamp" "$TRIAL/upload/" "$DEST/" | tee -a "$DEST/copy_log.txt"
    echo "$(date -Is) copied $TRIAL/upload/ -> $DEST/" | tee -a "$DEST/copy_log.txt"
    # the filled worksheet: check, back up the master, merge (fill empty cells, add columns, never overwrite)
    sheet=$TRIAL/upload/${tma}_metadata.csv
    if [ -f "$TRIAL/upload/metadata_$tma.csv" ] && [ ! -f "$sheet" ]; then
        echo "NOTE: upload/metadata_$tma.csv has the old name: rename it to ${tma}_metadata.csv to merge it"
    fi
    if [ -f "$sheet" ]; then
        [ -n "$PROJECT_ROOT" ] || { echo "ERROR: PROJECT_ROOT not set in the conf: not merged"; exit 1; }
        python "$WT/tools/metadata_sheet.py" merge --tma "$tma" --crops "$CROPS_DIR" --upload "$sheet" \
            --root "$PROJECT_ROOT" "${SETTINGS_ARGS[@]}" | tee -a "$DEST/copy_log.txt"
        exit "${PIPESTATUS[0]}"
    else
        echo "no upload/${tma}_metadata.csv: metadata.csv not touched"
    fi ;;
*)
    echo "ERROR: unknown command $cmd"; sed -n 2,15p "$0"; exit 1 ;;
esac
