#!/bin/bash
# Build the BIDS input view: a folder made only of symlinks to the raw data, with input fixes
# applied. The raw folder (RAW_DIR) is never touched. The view
#   - links the anatomical images named in ANAT_SUFFIXES (default: T1w only), every BOLD run and
#     single-band reference of the task TASK, and (if LINK_FMAPS=y) the fmap/ files;
#   - puts each file at sub-<label>/[ses-<label>/]<datatype>/<file name>, with the session taken
#     from the file name. This also repairs raw folders that lack the session level their file
#     names carry, which the BIDS validator rejects;
#   - applies <COHORT_DIR>/anat_overrides.tsv (for example, a T1w stored under the wrong name);
#   - leaves out the subjects in <COHORT_DIR>/input_exclusions.tsv;
#   - links the raw top-level sidecars (inherited metadata) and participants.tsv, and adds
#     task-<TASK>_bold.json with TaskName if the raw data have none;
#   - writes dataset_description.json and README.md, and the subject list
#     <COHORT_DIR>/subjects_all.txt.
# Links are relative when the raw data sit inside the repository, so they also resolve inside
# the containers (/project). Raw data elsewhere get absolute links, and common.sh mounts RAW_DIR
# at the same path in the containers. Each run first removes the old links and empty folders in
# the view (links only, never real files), so a rebuild never leaves stale links behind.
#
# Usage, from the repository root (fine on a login node, it only makes links):
#   bash scripts/hpc/02_make_bids_input.sh
# Set ALLOW_VALIDATOR_ERRORS=1 to accept a view the BIDS validator complains about (look first).
set -euo pipefail
source scripts/hpc/common.sh

RAW="$(abspath "$RAW_DIR")"
VIEW="$(abspath "$BIDS_DIR")"
OVERRIDES="$COHORT_DIR/anat_overrides.tsv"
EXCLUSIONS="$COHORT_DIR/input_exclusions.tsv"
[[ -d "$RAW" ]] || { echo "RAW_DIR not found: $RAW" >&2; exit 1; }
if [[ "$RAW" == "$VIEW" ]]; then
    echo "BIDS_DIR is the same as RAW_DIR, so there is no view to build. Skip this step." >&2
    exit 1
fi
# The only real files in the view are the three this script writes; anything else means the
# folder is not a view made by this script, so stop rather than mix the two.
GENERATED=(dataset_description.json README.md "task-${TASK}_bold.json")
if [[ -d "$VIEW" ]] && find "$VIEW" -mindepth 1 -type f ! -path "$VIEW/${GENERATED[0]}" \
        ! -path "$VIEW/${GENERATED[1]}" ! -path "$VIEW/${GENERATED[2]}" -print -quit | grep -q .; then
    echo "$VIEW holds real files, not only links. This script only manages links; move them aside first." >&2
    exit 1
fi
mkdir -p "$VIEW" logs "$COHORT_DIR"
LOG="logs/02_make_bids_input_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee "$LOG") 2>&1
echo "Building $VIEW from $RAW at $(date -Is)."

n_old=$(find "$VIEW" -mindepth 1 -type l | wc -l)
find "$VIEW" -mindepth 1 -type l -delete
for g in "${GENERATED[@]}"; do rm -f "$VIEW/$g"; done
find "$VIEW" -mindepth 1 -type d -empty -delete
echo "Cleared $n_old old links from the view."

if inside_proj "$RAW"; then RELATIVE=1; else RELATIVE=0; fi

link() {  # link <absolute source file> <path inside the view>
    local src="$1" dst="$VIEW/$2" target
    mkdir -p "$(dirname "$dst")"
    if [[ $RELATIVE == 1 ]]; then
        target="$(realpath -m -s --relative-to="$(dirname "$dst")" "$src")"
    else
        target="$src"
    fi
    ln -sfn "$target" "$dst"
    [[ -e "$dst" ]] || { echo "BROKEN LINK: $dst -> $target"; return 1; }
}

place() {  # place <file name> <datatype>: where a file goes in the view
    local name="$1" sub ses=""
    sub="${name%%_*}"
    if [[ "$name" =~ _(ses-[A-Za-z0-9]+)_ ]]; then ses="${BASH_REMATCH[1]}/"; fi
    echo "$sub/$ses$2/$name"
}

sidecar() {  # sidecar <image path>: the JSON next to an image
    local p="${1%.gz}"
    echo "${p%.nii}.json"
}

link_image() {  # link_image <source image> <file name in the view> <datatype>
    local src="$1" name="$2" dt="$3" js
    link "$src" "$(place "$name" "$dt")"
    js="$(sidecar "$src")"
    if [[ -f "$js" ]]; then link "$js" "$(place "$(sidecar "$name")" "$dt")"; fi
}

# Per-subject fixes, read from the cohort folder (both files are optional).
declare -A OVERRIDE_SRC OVERRIDE_DST
if [[ -f "$OVERRIDES" ]]; then
    while IFS= read -r line || [[ -n "$line" ]]; do
        line="${line%$'\r'}"
        IFS=$'\t' read -r sub src dst _ <<< "$line"
        if [[ -z "$sub" || "$sub" == subject || "$sub" == \#* ]]; then continue; fi
        OVERRIDE_SRC[$sub]="$src"; OVERRIDE_DST[$sub]="$dst"
    done < "$OVERRIDES"
fi
EXCLUDED=""
if [[ -f "$EXCLUSIONS" ]]; then
    EXCLUDED=$(tr -d '\r' < "$EXCLUSIONS" | cut -f1 | grep -v -e '^subject$' -e '^#' -e '^$' || true)
fi

n_sub=0; problems=0
: > "$COHORT_DIR/subjects_all.txt"
for subdir in "$RAW"/sub-*/; do
    sub=$(basename "$subdir")
    if grep -qxF "$sub" <<< "$EXCLUDED"; then
        echo "skipping $sub (listed in $EXCLUSIONS)"
        continue
    fi

    n_anat=0
    if [[ -n "${OVERRIDE_SRC[$sub]:-}" ]]; then
        # Source is a path under RAW_DIR, with or without the image extension.
        stem="${OVERRIDE_SRC[$sub]%.json}"; stem="${stem%.gz}"; stem="${stem%.nii}"
        dst="${OVERRIDE_DST[$sub]%.gz}"; dst="${dst%.nii}"
        for ext in nii.gz nii; do
            if [[ -f "$RAW/$stem.$ext" ]]; then
                link_image "$RAW/$stem.$ext" "$dst.$ext" anat
                n_anat=$((n_anat + 1))
                break
            fi
        done
        echo "$sub: anatomical image taken from $stem (anat_overrides.tsv)"
    else
        for suffix in $ANAT_SUFFIXES; do
            while IFS= read -r -d '' f; do
                link_image "$f" "$(basename "$f")" anat
                n_anat=$((n_anat + 1))
            done < <(find "$subdir" -path '*/anat/*' \( -name "*_${suffix}.nii.gz" -o -name "*_${suffix}.nii" \) -print0)
        done
    fi

    n_bold=0
    while IFS= read -r -d '' f; do
        link_image "$f" "$(basename "$f")" func
        if [[ "$f" == *bold.nii* ]]; then n_bold=$((n_bold + 1)); fi
    done < <(find "$subdir" -path '*/func/*' \( -name "*_task-${TASK}_*bold.nii.gz" -o -name "*_task-${TASK}_*bold.nii" \
                -o -name "*_task-${TASK}_*sbref.nii.gz" -o -name "*_task-${TASK}_*sbref.nii" \) -print0)

    if [[ "$LINK_FMAPS" == y ]]; then
        while IFS= read -r -d '' f; do
            link "$f" "$(place "$(basename "$f")" fmap)"
        done < <(find "$subdir" -path '*/fmap/*' -type f -print0)
    fi

    if [[ $n_anat -lt 1 || $n_bold -lt 1 ]]; then
        echo "PROBLEM: $sub has $n_anat anatomical image(s) and $n_bold BOLD run(s) of task $TASK"
        problems=$((problems + 1))
    fi
    if [[ $n_anat -gt 1 ]]; then echo "note: $sub has $n_anat anatomical images; fMRIPrep will combine them"; fi
    echo "$sub" >> "$COHORT_DIR/subjects_all.txt"
    n_sub=$((n_sub + 1))
done

# Top-level files: sidecars that subjects inherit metadata from, and participants.tsv.
for f in "$RAW"/*.json "$RAW"/participants.tsv "$RAW"/participants.json; do
    [[ -f "$f" ]] || continue
    [[ "$(basename "$f")" == dataset_description.json ]] && continue
    link "$f" "$(basename "$f")"
done
# BIDS requires TaskName. A top-level sidecar is inherited by every file it matches, so this one
# file covers all runs; a TaskName in a run's own sidecar still wins.
if [[ ! -e "$VIEW/task-${TASK}_bold.json" ]]; then
    printf '{\n  "TaskName": "%s"\n}\n' "$TASK" > "$VIEW/task-${TASK}_bold.json"
fi

COMMIT=$(code_version)
if [[ -n "$(git -C "$PROJ" status --porcelain scripts/ config/ 2>/dev/null)" ]]; then COMMIT="${COMMIT}-dirty"; fi
# The validator wants real URIs here, so encode spaces in the path.
RAW_URI="file://${RAW// /%20}"
cat > "$VIEW/dataset_description.json" <<EOF
{
  "Name": "$DATASET_NAME",
  "BIDSVersion": "1.10.0",
  "DatasetType": "raw",
  "GeneratedBy": [{
    "Name": "02_make_bids_input.sh",
    "Version": "$COMMIT",
    "Description": "Symlink view of the raw data with input fixes; see README.md"
  }],
  "SourceDatasets": [{"URL": "$RAW_URI"}]
}
EOF

cat > "$VIEW/README.md" <<EOF
# $DATASET_NAME

Symlinks only. The real files live in $RAW_DIR and are never modified.
Built by scripts/hpc/02_make_bids_input.sh at commit $COMMIT on $(date +%F).

- Included: anatomical images ($ANAT_SUFFIXES), BOLD runs and single-band references of task
  "$TASK"$( [[ "$LINK_FMAPS" == y ]] && echo ", and fieldmaps" ).
- Files sit at sub-<label>/[ses-<label>/]<datatype>/, with the session taken from each file name.
- Anatomical overrides: $COHORT_DIR/anat_overrides.tsv. Excluded subjects: $COHORT_DIR/input_exclusions.tsv.
- task-${TASK}_bold.json at the top supplies TaskName if the raw data did not.
- Subjects in this view: $n_sub (listed in $COHORT_DIR/subjects_all.txt).

Rebuild from the repository root with: bash scripts/hpc/02_make_bids_input.sh
EOF

n_broken=$(find "$VIEW" -xtype l | wc -l)
n_anat=$(find "$VIEW" -path '*/anat/*' -name '*.nii*' | wc -l)
n_bold=$(find "$VIEW" -path '*/func/*' -name '*bold.nii*' | wc -l)
echo; echo "Subjects linked: $n_sub (list written to $COHORT_DIR/subjects_all.txt)"
echo "Subjects missing an anatomical image or a BOLD run (should be 0): $problems"
echo "Broken links (should be 0): $n_broken"
echo "Anatomical image links: $n_anat   BOLD run links: $n_bold"

load_apptainer >/dev/null 2>&1 || true
n_err=unknown
if [[ -f "$FMRIPREP_SIF" ]] && command -v apptainer >/dev/null \
        && apptainer exec --cleanenv "$FMRIPREP_SIF" which bids-validator >/dev/null 2>&1; then
    VREPORT="logs/02_bids_validator_$(date +%Y%m%d_%H%M%S).txt"
    echo; echo "Running bids-validator from the fMRIPrep image"
    apptainer exec --cleanenv "${BINDS[@]}" "$FMRIPREP_SIF" bids-validator "$(in_container "$VIEW")" \
        > "$VREPORT" 2>&1 || true
    # Strip the color codes, then list the headline of each error and warning.
    sed 's/\x1b\[[0-9;]*m//g' "$VREPORT" | grep -E '^\s*[0-9]+: \[(ERR|WARN)\]' | cut -c1-140 || true
    n_err=$(sed 's/\x1b\[[0-9;]*m//g' "$VREPORT" | grep -c '\[ERR\]' || true)
    echo "Validator errors (should be 0): $n_err. Full report: $VREPORT"
else
    echo "WARNING: could not run bids-validator from $FMRIPREP_SIF (run step 01 first), so the view is not validated."
fi

if [[ $n_broken -ne 0 || $problems -ne 0 || $n_sub -eq 0 ]]; then
    echo "Something does not add up (see the counts above). Stopping here; fix the inputs before submitting."
    exit 1
fi
if [[ "$n_err" != 0 && "${ALLOW_VALIDATOR_ERRORS:-0}" != 1 ]]; then
    echo "The view is not validated, or the validator found errors. Look at the report, then fix the"
    echo "inputs or rerun with ALLOW_VALIDATOR_ERRORS=1 if the errors do not matter for fMRIPrep."
    exit 1
fi
echo "Done, all counts check out. Saved to $LOG."
