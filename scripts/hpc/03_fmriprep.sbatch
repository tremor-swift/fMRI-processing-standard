#!/bin/bash
#SBATCH --job-name=fmriprep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=36gb
#SBATCH --time=24:00:00
# Account, QOS, resources (from the config), array range, and log path are added by submit.sh:
#   bash scripts/hpc/submit.sh fmriprep cohort/subjects_pilot.txt
#
# One array task = one subject from the list given as the first argument.
# Why these settings: README.md, "Why it is built this way".
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source scripts/hpc/common.sh
load_apptainer

LIST="$1"
SUB=$(subject_from_list "$LIST" "$SLURM_ARRAY_TASK_ID") \
    || { echo "No subject on line $SLURM_ARRAY_TASK_ID of $LIST"; exit 1; }
[[ -f "$FS_LICENSE" ]] || { echo "FreeSurfer license not found at $FS_LICENSE (set FS_LICENSE in config/local.sh)"; exit 1; }
[[ -f "$FMRIPREP_SIF" ]] || { echo "Missing $FMRIPREP_SIF, run step 01 first"; exit 1; }
[[ -d "$(abspath "$BIDS_DIR")/$SUB" ]] || { echo "$SUB not found in $BIDS_DIR"; exit 1; }

WORK="work/fmriprep/$SUB"
mkdir -p "$WORK" output/fmriprep

# All subjects share one FreeSurfer subjects folder, and on first use fMRIPrep copies fsaverage
# into it. Two jobs doing that in the same second can leave a half-deleted copy and crash one of
# them (docs/TROUBLESHOOTING.md). recon-all itself replaces an incomplete copy with a link to the
# container's own fsaverage, so make that link up front. Making a link is all-or-nothing, so
# parallel jobs cannot leave it half done. The link only resolves inside the container, which is
# fine: nothing outside the container reads it.
FSDIR=output/fmriprep/sourcedata/freesurfer
FSAVG_IN_CONTAINER=/opt/freesurfer/subjects/fsaverage
mkdir -p "$FSDIR"
[[ -L "$FSDIR/fsaverage" ]] || ln -sT "$FSAVG_IN_CONTAINER" "$FSDIR/fsaverage" 2>/dev/null || true
if [[ "$(readlink "$FSDIR/fsaverage" 2>/dev/null)" != "$FSAVG_IN_CONTAINER" ]]; then
    echo "$FSDIR/fsaverage is not a link to $FSAVG_IN_CONTAINER. It may be a real folder"
    echo "left by an older run. Look at it and move it aside before rerunning; not touching it."
    exit 1
fi

IGNORE_ARGS=()
if [[ -n "$FMRIPREP_IGNORE" ]]; then read -r -a IGNORE_ARGS <<< "--ignore $FMRIPREP_IGNORE"; fi
read -r -a SPACES <<< "$OUTPUT_SPACE"
read -r -a EXTRA <<< "$FMRIPREP_EXTRA_ARGS"

echo "fMRIPrep $FMRIPREP_TAG ($FMRIPREP_DIGEST) on $SUB"
echo "host $(hostname), job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}, started $(date -Is)"
echo "code version: $(code_version)"

set +e
apptainer run --cleanenv "${BINDS[@]}" "$FMRIPREP_SIF" \
    "$(in_container "$BIDS_DIR")" "$CPROJ/output/fmriprep" participant \
    --participant-label "${SUB#sub-}" \
    --skip-bids-validation \
    --output-spaces "${SPACES[@]}" \
    --fs-license-file "$CONTAINER_LICENSE" \
    --nthreads "$SLURM_CPUS_PER_TASK" \
    --omp-nthreads "$SLURM_CPUS_PER_TASK" \
    --mem-mb "$FMRIPREP_TOOL_MEM_MB" \
    --random-seed "$RANDOM_SEED" \
    --skull-strip-fixed-seed \
    -w "$CPROJ/$WORK" \
    --notrack \
    --stop-on-first-crash \
    ${IGNORE_ARGS[@]+"${IGNORE_ARGS[@]}"} \
    ${EXTRA[@]+"${EXTRA[@]}"}
status=$?
set -e

echo "$SUB finished with exit code $status at $(date -Is)"
printf '%s\t%s\t%s\t%s\n' "$(date -Is)" "$SUB" "${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}" "$status" >> logs/fmriprep_status.tsv
exit $status
