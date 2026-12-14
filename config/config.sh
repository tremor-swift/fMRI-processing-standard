# Pipeline settings. This file is sourced by scripts/hpc/common.sh; it is not run on its own.
#
# The defaults are the settings I used in my own study. README.md ("Why it is built this way")
# explains each one; read that section before changing anything below the "Cluster" block.
#
# Put values that belong to your lab or machine (SLURM account, license path) in
# config/local.sh instead. That file is read after this one, overrides it, and is ignored by git.
# Example config/local.sh:
#   SLURM_ACCOUNT="my-lab"
#   SLURM_QOS="my-lab"
#   FS_LICENSE="/home/me/freesurfer_license.txt"

# --- Cluster ----------------------------------------------------------------------------------
SLURM_ACCOUNT=""                 # empty: use your default SLURM account
SLURM_QOS=""                     # empty: use the default QOS
MAX_PARALLEL=5                   # array tasks running at once; keep it low on shared allocations
APPTAINER_MODULE="apptainer"     # module that provides apptainer; empty if it is already on PATH

# --- Inputs -----------------------------------------------------------------------------------
RAW_DIR="data/raw"               # raw BIDS or BIDS-like data; never modified
BIDS_DIR="output/bids_input"     # what fMRIPrep reads. Step 02 builds a view of links here.
                                 # If the raw data are valid BIDS and need no fixes, you can set
                                 # BIDS_DIR="$RAW_DIR" and skip step 02.
TASK="rest"                      # BIDS task label of the resting-state runs
ANAT_SUFFIXES="T1w"              # anatomical images linked into the view (e.g. "T1w T2w")
LINK_FMAPS="y"                   # link fmap/ files into the view so fMRIPrep can use them
COHORT_DIR="cohort"              # subject lists and per-subject tables; ignored by git
DATASET_NAME="Resting-state fMRI, BIDS input view"
FS_LICENSE="licenses/freesurfer_license.txt"   # FreeSurfer license; free at surfer.nmr.mgh.harvard.edu

# --- Pinned software (pulled by digest, never by tag alone) ----------------------------------
FMRIPREP_TAG="25.2.7"
FMRIPREP_DIGEST="sha256:bd222fba3a9f07d6ecaa680c412907945106b846a76cd4fbfd86e61667c435f8"
XCPD_TAG="26.2.0"
XCPD_DIGEST="sha256:a919b121d1da8e090bfb3594f49ffeb5ddf2ab491327b04a7b8a1f304b64e7ca"

# --- fMRIPrep ---------------------------------------------------------------------------------
OUTPUT_SPACE="MNI152NLin6Asym:res-2"   # must be the template and grid the atlas is drawn on
FMRIPREP_IGNORE="slicetiming"          # values for --ignore; "" turns slice timing correction on
FMRIPREP_EXTRA_ARGS=""                 # any other fMRIPrep flags, passed as written
FMRIPREP_CPUS=8
FMRIPREP_MEM_GB=36                     # SLURM memory per subject
FMRIPREP_TOOL_MEM_MB=32000             # memory fMRIPrep plans for; keep it under FMRIPREP_MEM_GB
FMRIPREP_TIME="24:00:00"
RANDOM_SEED=20261029

# --- XCP-D ------------------------------------------------------------------------------------
ATLAS_NAME="MSB"                 # atlas name for --atlases. A built-in XCP-D atlas also works
                                 # (for example 4S456Parcels); then set ATLAS_DIR="".
ATLAS_DIR="output/atlas"         # BIDS-Atlas dataset from scripts/atlas/make_bids_atlas.py
MIN_COVERAGE=0.5                 # parcels with less of their volume inside the BOLD mask become NaN
NUISANCE="36P"                   # 6 motion + WM + CSF + global signal, derivatives and squares
DESPIKE="y"
FD_THRESH=0.5                    # censor frames with framewise displacement above this (mm)
MIN_TIME=300                     # drop runs with less clean data than this (seconds)
LOWER_BPF=0.01
UPPER_BPF=0.08
BPF_ORDER=2
SMOOTHING=0
MOTION_FILTER="none"             # "lp" or "notch" also need flags in XCPD_EXTRA_ARGS
XCPD_EXTRA_ARGS=""               # any other XCP-D flags, passed as written
XCPD_CPUS=4
XCPD_MEM_GB=48                   # sized for 600-volume multiband runs; 20 GB was too little
XCPD_TOOL_MEM_MB=40000
XCPD_TIME="03:00:00"
