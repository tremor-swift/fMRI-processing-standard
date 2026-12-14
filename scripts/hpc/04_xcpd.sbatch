#!/bin/bash
#SBATCH --job-name=xcpd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48gb
#SBATCH --time=03:00:00
# Account, QOS, resources (from the config), array range, and log path are added by submit.sh:
#   bash scripts/hpc/submit.sh xcpd cohort/subjects_pilot.txt
#
# Denoising and parcellation. Mode 'none' means every setting below is spelled out instead of
# inherited from a preset: the 'linc' preset, for example, silently turns censoring off
# (fd-thresh 0) and smooths at 6 mm.
# Memory: size it for the longest run in the dataset. A 600-volume multiband run ran out of
# memory at 20 GB, and nipype then hung until the time limit instead of failing.
# Why these settings: README.md, "Why it is built this way".
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source scripts/hpc/common.sh
load_apptainer

LIST="$1"
SUB=$(subject_from_list "$LIST" "$SLURM_ARRAY_TASK_ID") \
    || { echo "No subject on line $SLURM_ARRAY_TASK_ID of $LIST"; exit 1; }
[[ -f "$XCPD_SIF" ]] || { echo "Missing $XCPD_SIF, run step 01 first"; exit 1; }
# A failed fMRIPrep run still leaves a sub-X folder behind, so look for the confounds file instead.
find "output/fmriprep/$SUB" -path '*/func/*' -name '*_desc-confounds_timeseries.tsv' -print -quit 2>/dev/null | grep -q . \
    || { echo "No finished fMRIPrep output for $SUB yet (no confounds file)"; exit 1; }

ATLAS_ARGS=()
read -r -a ATLASES <<< "$ATLAS_NAME"
if [[ -n "${ATLAS_DIR:-}" ]]; then
    [[ -f "$(abspath "$ATLAS_DIR")/dataset_description.json" ]] \
        || { echo "No atlas dataset at $ATLAS_DIR (run scripts/atlas/make_bids_atlas.py first)"; exit 1; }
    ATLAS_ARGS+=(--datasets "customatlas=$(in_container "$ATLAS_DIR")")
fi
ATLAS_ARGS+=(--atlases "${ATLASES[@]}")
read -r -a EXTRA <<< "$XCPD_EXTRA_ARGS"

WORK="work/xcp_d/$SUB"
mkdir -p "$WORK" output/xcp_d

echo "XCP-D $XCPD_TAG ($XCPD_DIGEST) on $SUB"
echo "host $(hostname), job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}, started $(date -Is)"
echo "code version: $(code_version)"

set +e
apptainer run --cleanenv "${BINDS[@]}" "$XCPD_SIF" \
    "$CPROJ/output/fmriprep" "$CPROJ/output/xcp_d" participant \
    --participant-label "${SUB#sub-}" \
    --mode none \
    --input-type fmriprep \
    --file-format nifti \
    "${ATLAS_ARGS[@]}" \
    --min-coverage "$MIN_COVERAGE" \
    --nuisance-regressors "$NUISANCE" \
    --despike "$DESPIKE" \
    --dummy-scans auto \
    --fd-thresh "$FD_THRESH" \
    --min-time "$MIN_TIME" \
    --censor-between 0 \
    --motion-filter-type "$MOTION_FILTER" \
    --lower-bpf "$LOWER_BPF" \
    --upper-bpf "$UPPER_BPF" \
    --bpf-order "$BPF_ORDER" \
    --smoothing "$SMOOTHING" \
    --output-type censored \
    --combine-runs n \
    --output-run-wise-correlations y \
    --skip alff reho \
    --linc-qc y \
    --abcc-qc n \
    --warp-surfaces-native2std n \
    --nthreads "$SLURM_CPUS_PER_TASK" \
    --omp-nthreads "$SLURM_CPUS_PER_TASK" \
    --mem-mb "$XCPD_TOOL_MEM_MB" \
    -w "$CPROJ/$WORK" \
    --notrack \
    ${EXTRA[@]+"${EXTRA[@]}"}
status=$?
set -e

echo "$SUB finished with exit code $status at $(date -Is)"
printf '%s\t%s\t%s\t%s\n' "$(date -Is)" "$SUB" "${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}" "$status" >> logs/xcpd_status.tsv
exit $status
