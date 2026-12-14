# Shared setup for every step in scripts/hpc/. This file is sourced, not run.
# It reads config/config.sh (then config/local.sh, if present) and builds the container setup.
# Every path is built from the repository root, so run things from there.

PROJ="$(pwd)"
if [[ ! -f "$PROJ/scripts/hpc/common.sh" || ! -f "$PROJ/config/config.sh" ]]; then
    echo "Please run from the repository root (the folder with scripts/ and config/). You are in: $PROJ" >&2
    exit 1
fi
source "$PROJ/config/config.sh"
if [[ -f "$PROJ/config/local.sh" ]]; then
    source "$PROJ/config/local.sh"
fi

# Absolute path, without resolving symlinks.
abspath() {
    if [[ "$1" == /* ]]; then echo "$1"; else echo "$PROJ/$1"; fi
}

FS_LICENSE="$(abspath "$FS_LICENSE")"
FMRIPREP_SIF="$PROJ/containers/fmriprep-${FMRIPREP_TAG}.sif"
XCPD_SIF="$PROJ/containers/xcp_d-${XCPD_TAG}.sif"

# On some login nodes TMPDIR points at a folder that does not exist, and apptainer then drops a
# tmp/ folder into the current directory. Give it a real home under work/ instead.
if [[ -n "${TMPDIR:-}" && ! -d "$TMPDIR" ]]; then
    export TMPDIR="$PROJ/work/tmp"
    mkdir -p "$TMPDIR"
fi

# --- Container environment -------------------------------------------------------------------
# The repository is mounted at /project inside the containers. That also sidesteps spaces in the
# real path, which FreeSurfer does not tolerate. Folders outside the repository (raw data, an
# atlas kept elsewhere) are mounted read-only at their own path.
CPROJ="/project"
CONTAINER_LICENSE="/fslicense/$(basename "$FS_LICENSE")"
BINDS=(-B "$PROJ:$CPROJ" -B "$(dirname "$FS_LICENSE"):/fslicense:ro")

inside_proj() {
    local p
    p="$(abspath "$1")"
    [[ "$p" == "$PROJ" || "$p" == "$PROJ"/* ]]
}

# Path of a file or folder as the containers see it.
in_container() {
    local p
    p="$(abspath "$1")"
    if inside_proj "$p"; then echo "$CPROJ${p#"$PROJ"}"; else echo "$p"; fi
}

for _dir in "$RAW_DIR" "$BIDS_DIR" "${ATLAS_DIR:-}"; do
    if [[ -n "$_dir" ]] && ! inside_proj "$_dir"; then
        BINDS+=(-B "$(abspath "$_dir"):$(abspath "$_dir"):ro")
    fi
done
unset _dir

export APPTAINERENV_TEMPLATEFLOW_HOME="$CPROJ/templateflow"
export APPTAINERENV_TEMPLATEFLOW_AUTOUPDATE=0      # use the pre-fetched cache, never the network
export APPTAINERENV_PYTHONNOUSERSITE=1             # keep ~/.local Python packages out of the container
export APPTAINER_CACHEDIR="$PROJ/containers/.cache"

load_apptainer() {
    if [[ -n "$APPTAINER_MODULE" ]] && command -v module >/dev/null 2>&1; then
        module load "$APPTAINER_MODULE"
    fi
    command -v apptainer >/dev/null 2>&1 || {
        echo "apptainer not found. Set APPTAINER_MODULE in config/local.sh, or put apptainer on PATH." >&2
        exit 1
    }
}

code_version() {
    git -C "$PROJ" rev-parse --short HEAD 2>/dev/null || echo unknown
}

# The subject on line <n> of a list, ignoring blank lines and Windows line endings.
# Lines may be written with or without the "sub-" prefix.
subject_from_list() {  # subject_from_list <list file> <n>
    local line
    line=$(tr -d '\r' < "$1" | grep -v '^[[:space:]]*$' | sed -n "${2}p" | tr -d '[:space:]')
    [[ -n "$line" ]] && echo "sub-${line#sub-}"
}

count_subjects() {  # count_subjects <list file>
    tr -d '\r' < "$1" | grep -cv '^[[:space:]]*$' || true
}
