#!/bin/bash
# Submit one pipeline step to SLURM, with the account, QOS, resources, and log names from the
# config. Every submission is appended to logs/submissions.tsv, so job IDs can be traced later.
#
# Usage, from the repository root:
#   bash scripts/hpc/submit.sh containers
#   bash scripts/hpc/submit.sh fmriprep cohort/subjects_pilot.txt [max_parallel]
#   bash scripts/hpc/submit.sh xcpd     cohort/subjects_pilot.txt [max_parallel]
# max_parallel defaults to MAX_PARALLEL in the config.
set -euo pipefail
source scripts/hpc/common.sh
mkdir -p logs

STEP="${1:?step: containers, fmriprep, or xcpd}"
COMMON=(--parsable)
if [[ -n "$SLURM_ACCOUNT" ]]; then COMMON+=(--account="$SLURM_ACCOUNT"); fi
if [[ -n "$SLURM_QOS" ]]; then COMMON+=(--qos="$SLURM_QOS"); fi

case "$STEP" in
    containers)
        LIST="-"; N=1
        JOB=$(sbatch "${COMMON[@]}" --output="logs/%x_%j.log" scripts/hpc/01_build_containers.sbatch)
        ;;
    fmriprep|xcpd)
        LIST="${2:?subject list file, e.g. cohort/subjects_pilot.txt}"
        [[ -f "$LIST" ]] || { echo "Subject list not found: $LIST" >&2; exit 1; }
        MAXPAR="${3:-$MAX_PARALLEL}"
        N=$(count_subjects "$LIST")
        [[ "$N" -gt 0 ]] || { echo "No subjects in $LIST" >&2; exit 1; }
        if [[ "$STEP" == fmriprep ]]; then
            SCRIPT=scripts/hpc/03_fmriprep.sbatch
            RES=(--cpus-per-task="$FMRIPREP_CPUS" --mem="${FMRIPREP_MEM_GB}gb" --time="$FMRIPREP_TIME")
        else
            SCRIPT=scripts/hpc/04_xcpd.sbatch
            RES=(--cpus-per-task="$XCPD_CPUS" --mem="${XCPD_MEM_GB}gb" --time="$XCPD_TIME")
        fi
        JOB=$(sbatch "${COMMON[@]}" "${RES[@]}" --array="1-${N}%${MAXPAR}" \
              --output="logs/%x_%A_%a.log" "$SCRIPT" "$LIST")
        ;;
    *)
        echo "Unknown step '$STEP'. Try containers, fmriprep, or xcpd." >&2
        exit 1
        ;;
esac

if [[ ! -f logs/submissions.tsv ]]; then
    printf 'submitted\tstep\tjob_id\tsubject_list\tn\tcommit\n' > logs/submissions.tsv
fi
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date -Is)" "$STEP" "$JOB" "$LIST" "$N" "$(code_version)" >> logs/submissions.tsv
echo "Submitted $STEP as job $JOB ($N task(s)). Logs will appear in logs/. Check with: squeue -u \$USER"
