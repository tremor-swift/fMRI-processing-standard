#!/bin/bash
#SBATCH --job-name=build_containers
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=03:00:00
# Account, QOS, and log path are added by submit.sh:
#   bash scripts/hpc/submit.sh containers
#
# Pulls fMRIPrep and XCP-D by digest (not just by tag, so the image cannot change under you),
# records provenance, pre-fetches TemplateFlow templates, and saves each tool's --help so every
# flag can be checked against the exact build.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source scripts/hpc/common.sh
load_apptainer

mkdir -p containers "$APPTAINER_CACHEDIR" templateflow logs
export APPTAINER_TMPDIR="${TMPDIR:-$PROJ/containers/.tmp}"
mkdir -p "$APPTAINER_TMPDIR"
echo "Building containers on $(hostname) at $(date -Is)."
apptainer --version

pull() {  # pull <sif> <docker repo> <digest>
    if [[ -f "$1" ]]; then
        echo "$1 already exists, leaving it alone."
    else
        echo "Pulling $2@$3"
        apptainer pull "$1" "docker://$2@$3"
    fi
}
pull "$FMRIPREP_SIF" nipreps/fmriprep "$FMRIPREP_DIGEST"
pull "$XCPD_SIF" pennlinc/xcp_d "$XCPD_DIGEST"

# Provenance table: what was asked for and a checksum of what arrived.
PROV=containers/provenance.tsv
[[ -f "$PROV" ]] || printf 'image\ttag\tdocker_digest\tsif_sha256\tpulled_on\tapptainer\n' > "$PROV"
for row in "fmriprep|$FMRIPREP_TAG|$FMRIPREP_DIGEST|$FMRIPREP_SIF" "xcp_d|$XCPD_TAG|$XCPD_DIGEST|$XCPD_SIF"; do
    IFS='|' read -r name tag digest sif <<< "$row"
    if ! grep -qP "^${name}\t${tag}\t" "$PROV"; then
        sha=$(sha256sum "$sif" | cut -d' ' -f1)
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$tag" "$digest" "$sha" "$(date +%F)" "$(apptainer --version)" >> "$PROV"
    fi
done
cat "$PROV"

echo; echo "Checking that the repository binds into the container"
apptainer exec --cleanenv -B "$PROJ:$CPROJ" "$FMRIPREP_SIF" ls "$CPROJ"

echo; echo "Versions and full --help, saved for checking flags against the exact build"
# The bind matters even here: TemplateFlow sets itself up at import and looks for /project/templateflow.
apptainer run --cleanenv -B "$PROJ:$CPROJ" "$FMRIPREP_SIF" --version
apptainer run --cleanenv -B "$PROJ:$CPROJ" "$XCPD_SIF" --version
apptainer run --cleanenv -B "$PROJ:$CPROJ" "$FMRIPREP_SIF" --help > "logs/fmriprep-${FMRIPREP_TAG}_help.txt" 2>&1 || true
apptainer run --cleanenv -B "$PROJ:$CPROJ" "$XCPD_SIF" --help > "logs/xcp_d-${XCPD_TAG}_help.txt" 2>&1 || true

echo; echo "Pre-fetching TemplateFlow, so compute nodes never need the network"
OUT_TEMPLATE="${OUTPUT_SPACE%%:*}"
APPTAINERENV_TEMPLATEFLOW_AUTOUPDATE=1 apptainer exec --cleanenv -B "$PROJ:$CPROJ" "$FMRIPREP_SIF" python -c "
from templateflow import api
for tpl in sorted({'OASIS30ANTs', 'MNI152NLin6Asym', 'MNI152NLin2009cAsym', 'fsaverage', 'fsLR', '$OUT_TEMPLATE'}):
    files = api.get(tpl)
    print(tpl, len(files) if isinstance(files, list) else 1, 'files')
"
# XCP-D may ship a newer TemplateFlow client; let it top up the same cache.
APPTAINERENV_TEMPLATEFLOW_AUTOUPDATE=1 apptainer exec --cleanenv -B "$PROJ:$CPROJ" "$XCPD_SIF" python -c "
from templateflow import api
for tpl in sorted({'MNI152NLin6Asym', 'MNI152NLin2009cAsym', 'fsLR', '$OUT_TEMPLATE'}):
    api.get(tpl)
print('xcp_d templateflow check done')
"
du -sh templateflow containers
echo "Done at $(date -Is). Containers are ready."
