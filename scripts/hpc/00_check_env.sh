#!/bin/bash
# Look around the cluster before anything heavy runs. Light enough for a login node.
# Writes everything to logs/, so it can be read later or from another machine.
#
# Usage, from the repository root:
#   bash scripts/hpc/00_check_env.sh
set -u
source scripts/hpc/common.sh

mkdir -p logs
LOG="logs/00_check_env_$(date +%Y%m%d_%H%M%S).log"

{
    echo "=== When and where"
    date -Is
    echo "host: $(hostname)   user: $USER"
    echo "repository root: $PROJ"
    echo "real path: $(readlink -f "$PROJ")"
    echo "code version: $(code_version)"

    echo; echo "=== SLURM accounts and QOS this user can submit with"
    if command -v sacctmgr >/dev/null; then
        sacctmgr -nP show assoc user="$USER" format=account,qos 2>&1 | head -20
    else
        echo "sacctmgr not found (is this a SLURM cluster?)"
    fi
    echo "config: SLURM_ACCOUNT='${SLURM_ACCOUNT}' SLURM_QOS='${SLURM_QOS}' MAX_PARALLEL=${MAX_PARALLEL}"

    echo; echo "=== Storage"
    df -h "$PROJ" 2>&1

    echo; echo "=== Apptainer"
    if [[ -n "$APPTAINER_MODULE" ]] && command -v module >/dev/null 2>&1; then
        module load "$APPTAINER_MODULE" 2>&1
    fi
    command -v apptainer >/dev/null && apptainer --version || echo "apptainer NOT FOUND"

    echo; echo "=== FreeSurfer license"
    echo "config points to: $FS_LICENSE"
    if [[ -f "$FS_LICENSE" ]]; then
        echo "  found"
        grep -q $'\r' "$FS_LICENSE" && echo "  WARNING: it has Windows line endings; convert it with dos2unix"
    else
        echo "  NOT FOUND, set FS_LICENSE in config/local.sh"
    fi

    echo; echo "=== Inputs"
    echo "RAW_DIR=$RAW_DIR  ($(ls -d "$(abspath "$RAW_DIR")"/sub-* 2>/dev/null | wc -l) sub-* folders)"
    echo "BIDS_DIR=$BIDS_DIR"
    echo "ATLAS_NAME=$ATLAS_NAME  ATLAS_DIR=${ATLAS_DIR:-<built-in atlas>}"
    if [[ -n "${ATLAS_DIR:-}" ]]; then
        ls -1 "$(abspath "$ATLAS_DIR")"/atlas-"${ATLAS_NAME}"_description.json "$(abspath "$ATLAS_DIR")"/tpl-*/*atlas-"${ATLAS_NAME}"*_dseg.* 2>&1
    fi
    echo "Container binds: ${BINDS[*]}"

    echo; echo "=== Containers already present"
    ls -la containers 2>/dev/null || echo "none yet"

    echo; echo "=== Can the repository be bound into a container?"
    if [[ -f "$FMRIPREP_SIF" ]]; then
        apptainer exec --cleanenv -B "$PROJ:$CPROJ" "$FMRIPREP_SIF" ls "$CPROJ" 2>&1 | head
    else
        echo "skipped until step 01 has pulled the fMRIPrep image"
    fi
} 2>&1 | tee "$LOG"

echo
echo "Saved to $LOG."
