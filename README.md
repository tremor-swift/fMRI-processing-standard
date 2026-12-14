# rsfmri-connectome-pipeline

From raw resting-state fMRI to Fisher z connectivity matrices that are ready for graph analysis:
fMRIPrep, then XCP-D, then one node set shared by every subject. It runs on a SLURM cluster with
Apptainer.

I built this pipeline for my own multi-site work and am sharing it so that my lab, and anyone
reading my papers, can see exactly how the connectivity matrices were made and reuse the code on
their own data. I first ran it on baseline resting-state scans from the Parkinson's Progression
Markers Initiative (PPMI). That data set has several hundred people with Parkinson's disease
scanned at dozens of sites, on scanners from three vendors, with two BOLD protocols. Many of the
choices below come from that setting. I explain each one in
[Why it is built this way](#why-it-is-built-this-way), so you can decide whether it fits your
data.

**This repository holds code and documentation only.** It contains no imaging data, no clinical
data, and no subject lists. The `.gitignore` keeps `data/`, `output/`, `cohort/`, and the rest
out of git; please keep it that way when you use the code under a data use agreement.

## Contents
- [What it does](#what-it-does)
- [What you get](#what-you-get)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Step by step](#step-by-step)
- [Using the matrices in a graph analysis](#using-the-matrices-in-a-graph-analysis)
- [Settings](#settings)
- [Why it is built this way](#why-it-is-built-this-way)
- [Adapting it to your data](#adapting-it-to-your-data)
- [Repository layout](#repository-layout)
- [Testing](#testing)
- [Citing](#citing)
- [License and contact](#license-and-contact)

## What it does

```
raw data (BIDS or close to it, never modified)
  |
  |  02  BIDS input view: symlinks plus input fixes, checked by the BIDS validator
  v
  |  03  fMRIPrep 25.2.7: FreeSurfer recon-all, head-motion correction, boundary-based
  |      registration, BOLD written straight onto the atlas grid (MNI152NLin6Asym, 2 mm)
  v
  |  04  XCP-D 26.2.0: despiking, 36-parameter regression with global signal, censoring of
  |      frames with FD > 0.5 mm, 0.01 to 0.08 Hz band-pass, parcel time series, Pearson
  |      matrices, parcel coverage
  v
  |      group QC: motion, registration, recon-all, Euler number, parcel coverage
  v
  |      Fisher z per subject (all parcels; parcels without signal left blank)
  v
  |      node set: parcels valid in >= 99 percent of subjects; group stacks (.npy and .mat)
  v
         QC-FC, distance dependence, and a check that exclusions are not biased
```

Heavy steps (02 to 04) run as SLURM array jobs, one subject per task. The light steps (QC tables,
Fisher z, group stacks) are plain Python and run anywhere that can read the outputs.

## What you get

All under `output/` (ignored by git):

| what | where |
|---|---|
| fMRIPrep derivatives and one HTML report per subject | `output/fmriprep/` |
| XCP-D derivatives, Pearson matrices, parcel coverage, reports | `output/xcp_d/` |
| per-subject Fisher z matrices, every parcel (`n/a` where a parcel has no usable signal) | `output/connectivity/sub-*/.../func/*_stat-fisherz_relmat.tsv` |
| **group stacks for graph analysis** | `output/connectivity/group/<node set>/` |
| QC tables | `output/qc/fmriprep_group/`, `output/qc/xcpd_group/`, `output/qc/group_connectivity/` |

A node-set folder such as `output/connectivity/group/cov50-pct99/` holds:

| file | contents |
|---|---|
| `group_fisherz_<name>.npy` | Fisher z, subjects x nodes x nodes, float32 (Python) |
| `group_r_<name>.npy` | the same as Pearson r |
| `group_fisherz_<name>.mat` | `fisherz` and `r` as nodes x nodes x subjects, plus `node_names` and `subjects` (MATLAB, Brain Connectivity Toolbox) |
| `nodes.tsv` | node order: atlas index, name, hemisphere, network and other atlas columns, centroid in mm, percent of subjects valid |
| `subjects.tsv` | subject order, scanner, TR, mean FD, clean time |
| `nodes_dropped.tsv`, `subjects_dropped_coverage.tsv` | what the node set removed, and why |
| `exclusions_to_append.tsv` | the coverage exclusions, as rows for your exclusions log |

## Requirements
- A SLURM cluster with Apptainer (or Singularity). Containers take about 5 GB; while jobs run,
  `work/` needs several GB per subject, and you can delete it once the outputs pass QC.
- A FreeSurfer license (free from the FreeSurfer website).
- Python 3.10 or newer with numpy, pandas, scipy 1.11 or newer, and nibabel
  (`pip install -r requirements.txt`) for the light steps.
- Time, from my runs: fMRIPrep with recon-all took 3 to 6 hours per subject at 8 CPUs, and XCP-D
  about 5 minutes per subject at 4 CPUs (longer for 600-volume multiband runs).

## Quick start

```bash
git clone https://github.com/<your-user>/rsfmri-connectome-pipeline.git my-study
cd my-study
mkdir -p data licenses cohort
#   raw BIDS data      -> data/raw/  (or set RAW_DIR to where it lives)
#   FreeSurfer license -> licenses/freesurfer_license.txt (Unix line endings)
cp config/templates/*.tsv cohort/          # per-subject fixes and the exclusions log
echo 'SLURM_ACCOUNT="my-lab"' >> config/local.sh
echo 'ATLAS_NAME="MyAtlas"' >> config/local.sh      # the --name you give make_bids_atlas.py

bash scripts/hpc/00_check_env.sh                       # look around first
bash scripts/hpc/submit.sh containers                  # pull images, pre-fetch templates
python scripts/inventory/inventory.py data/raw output/inventory    # what is in the data?
python scripts/atlas/make_bids_atlas.py --image my_atlas.nii.gz --labels my_atlas.tsv \
    --name MyAtlas --res 2 --out output/atlas          # or use a built-in XCP-D atlas
bash scripts/hpc/02_make_bids_input.sh                 # writes cohort/subjects_all.txt

head -5 cohort/subjects_all.txt > cohort/subjects_pilot.txt     # better: pick them (step 5)
bash scripts/hpc/submit.sh fmriprep cohort/subjects_pilot.txt
bash scripts/hpc/submit.sh xcpd cohort/subjects_pilot.txt       # after fMRIPrep finishes
# look at the reports, then run everyone the same way with cohort/subjects_all.txt

python scripts/qc/fmriprep_group_qc.py
python scripts/qc/xcpd_group_qc.py --atlas MyAtlas
python scripts/post/make_fisherz.py subjects --atlas MyAtlas
python scripts/post/make_fisherz.py group --atlas MyAtlas --min-pct 99
python scripts/qc/group_connectivity_qc.py --group-dir output/connectivity/group/cov50-pct99
```

Every command runs from the repository root. The scripts print what they did and write logs to
`logs/`.

## Step by step

### 1. Set up
1. Clone the repository; this folder becomes your project folder. Data and outputs live inside it
   but stay out of git.
2. Put your lab's values in `config/local.sh` (ignored by git), for example:
   ```bash
   SLURM_ACCOUNT="my-lab"
   SLURM_QOS="my-lab"
   FS_LICENSE="/home/me/license.txt"
   ```
   Everything else in [`config/config.sh`](config/config.sh) defaults to the settings I used.
   Read [Why it is built this way](#why-it-is-built-this-way) before changing them.
3. `bash scripts/hpc/00_check_env.sh` lists your SLURM accounts, apptainer, the license, the
   inputs, and the container binds, and saves all of it in `logs/`.
4. `bash scripts/hpc/submit.sh containers` pulls fMRIPrep and XCP-D by digest, records their
   checksums in `containers/provenance.tsv`, saves each tool's `--help` in `logs/`, and downloads
   the TemplateFlow templates once, so compute jobs never touch the network.

### 2. Look at the data before choosing anything
```bash
python scripts/inventory/inventory.py data/raw output/inventory
python scripts/inventory/make_checksums.py data output/inventory/sha256_raw.txt raw
```
The inventory lists, per BOLD and T1w file: scanner, protocol (TR, volumes, multiband factor,
voxel size), whether SliceTiming and PhaseEncodingDirection exist, orientation, and any sidecar
field that could identify a person (only whether it is present). These answers decide the slice
timing and distortion correction settings, the XCP-D memory, and whether you need input fixes.
The checksum manifest lets you show later that the raw data never changed.

### 3. Atlas
- **Built-in XCP-D atlas:** set `ATLAS_NAME` (for example `4S456Parcels`) and `ATLAS_DIR=""` in
  `config/local.sh`.
- **Your own atlas:** package it once.
  ```bash
  python scripts/atlas/make_bids_atlas.py --image atlas.nii.gz --labels labels.tsv --name MyAtlas \
      --template MNI152NLin6Asym --res 2 --out output/atlas --fix-hemisphere-names \
      --reference "Schaefer A et al. (2018) Cereb Cortex 28:3095-3114"
  ```
  The label table needs an index column and a name column (TSV, CSV, or "index name" text);
  other columns such as `network_label` are carried into `nodes.tsv`. The script checks that the
  image and table agree, adds centroids and voxel counts, and reports any parcel whose name says
  the other hemisphere from its position. Check the printout: in my merged atlas every
  cerebellar label had left and right swapped.

Set `ATLAS_NAME` in `config/local.sh` to the `--name` you used, and pass the same name as
`--atlas` to the Python steps. The atlas must be drawn on the grid in `OUTPUT_SPACE` (default
`MNI152NLin6Asym:res-2`).

### 4. BIDS input view
```bash
bash scripts/hpc/02_make_bids_input.sh
```
This builds `output/bids_input/` out of symlinks to `RAW_DIR` and never changes the raw files. It
links T1w images, the BOLD runs and single-band references of task `TASK`, and fieldmaps. It puts
each file in `sub-X/[ses-Y/]<datatype>/` according to its name, adds `TaskName` if missing, and
applies two optional tables in `cohort/` (templates in `config/templates/`):

| file | columns | use |
|---|---|---|
| `cohort/input_exclusions.tsv` | `subject`, `reason` | subjects that cannot be processed, e.g. no T1w |
| `cohort/anat_overrides.tsv` | `subject`, `source`, `bids_name`, `reason` | link another file as the T1w, e.g. when T1w and FLAIR were swapped at conversion. `source` is a path under `RAW_DIR` without extension; `bids_name` is the file name to use in the view, without extension |

It then runs the BIDS validator from the fMRIPrep image and stops if links are broken, a subject
lacks a T1w or BOLD run, or the validator reports errors. The subject list it writes,
`cohort/subjects_all.txt`, feeds the next steps. If your raw data are already valid BIDS and need
no fixes, you can skip this step and set `BIDS_DIR="$RAW_DIR"`.

### 5. Pilot
Pick about five subjects that cover your scanners and protocols, plus at least one with high
motion. `scripts/qc/raw_motion_screen.py` ranks raw runs by a crude motion measure before
anything is processed.
```bash
bash scripts/hpc/submit.sh fmriprep cohort/subjects_pilot.txt
bash scripts/hpc/submit.sh xcpd cohort/subjects_pilot.txt     # once fMRIPrep has finished
```
Exit codes go to `logs/fmriprep_status.tsv` and `logs/xcpd_status.tsv`, job output to `logs/`.
Open every pilot report (`output/fmriprep/sub-*.html`, `output/xcp_d/sub-*.html`) and check skull
stripping, the surfaces, BOLD-to-T1w registration, the carpet plots before and after denoising,
and parcel coverage. In my project the pilot found three problems that would otherwise have hit
every subject (see [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md)).

### 6. Everyone
```bash
bash scripts/hpc/submit.sh fmriprep cohort/subjects_all.txt
bash scripts/hpc/submit.sh xcpd cohort/subjects_all.txt
```
At most `MAX_PARALLEL` tasks (default 5) run at once; raise it only if your allocation allows. A
failed subject can be rerun on its own with a one-line list. Never run fMRIPrep on a subject while
XCP-D is reading that subject's outputs. If XCP-D stops a subject with "No runs survived
high-motion outlier scrubbing", that run has less than `MIN_TIME` of clean data: that is the
exclusion rule working, not an error to fix.

### 7. Group QC and exclusions
```bash
python scripts/qc/fmriprep_group_qc.py           # motion, censoring preview, BBR, recon-all
python scripts/qc/xcpd_group_qc.py --atlas MyAtlas   # censoring, Dice, coverage, node-set table
python scripts/qc/freesurfer_euler.py            # T1w and surface quality
```
Then record every exclusion in `cohort/exclusions.tsv`, one row per subject, with columns
`subject_id session stage reason metric value threshold date decided_by`. The stages I used:

| stage | rule |
|---|---|
| `input` | cannot be processed (e.g. no T1w) |
| `xcpd` | XCP-D dropped the run: under `MIN_TIME` of clean data after censoring |
| `group_qc` | mean FD over 0.55 mm, or failed visual review |
| `coverage` | missing a node of the chosen node set (written for you in step 8) |

Any frame over 5 mm FD (flagged as `needs_visual_review`) gets a look at the report, not an
automatic exclusion. Look at every subject flagged by the Dice or Euler fences too.

### 8. Fisher z and the node set
```bash
python scripts/post/make_fisherz.py subjects --atlas MyAtlas
python scripts/post/make_fisherz.py group --atlas MyAtlas --min-pct 99
```
Before choosing `--min-pct`, read `output/qc/xcpd_group/nodeset_rule.tsv`: for several thresholds
it shows how many parcels you keep and how many subjects you lose. The group step writes the
stacks and an `exclusions_to_append.tsv` with one `coverage` row per dropped subject; append those
rows to `cohort/exclusions.tsv`. Changing the node set later only means rerunning the group step
(about a minute), never XCP-D.

### 9. Group connectivity QC
```bash
python scripts/qc/group_connectivity_qc.py --group-dir output/connectivity/group/cov50-pct99 \
    --covariates cohort/covariates.tsv --categorical site,protocol \
    --qcfc-model age_sex=age,sex --qcfc-model full=age,sex,protocol,site \
    --group-by protocol,manufacturer,site --stratify protocol \
    --motion-vs age,sex,severity --compare age,sex,severity,manufacturer,site
```
`cohort/covariates.tsv` is your own table, one row per subject with a `subject` column; the column
names above are examples. The script reports:
- mean FD and censoring by scanner, protocol, and site;
- where the coverage exclusions came from;
- QC-FC with its distance dependence;
- whether motion tracks your clinical variables;
- whether excluded subjects differ from included ones.

Put these numbers in the methods.

## Using the matrices in a graph analysis

```python
import numpy as np, pandas as pd
g = 'output/connectivity/group/cov50-pct99'
z = np.load(f'{g}/group_fisherz_cov50-pct99.npy')      # subjects x nodes x nodes
nodes = pd.read_csv(f'{g}/nodes.tsv', sep='\t')         # row and column order
subjects = pd.read_csv(f'{g}/subjects.tsv', sep='\t')   # first axis order
```
```matlab
S = load('output/connectivity/group/cov50-pct99/group_fisherz_cov50-pct99.mat');
W = S.fisherz(:, :, 1);     % nodes x nodes x subjects; diagonal is already 0
W(W < 0) = 0;               % positive weights only, before density thresholding
```

Things to know:
- **Not thresholded and not harmonized.** Both belong to the analysis.
- **Negative edges** come partly from global signal regression and should not be read as true
  anticorrelations. For density (proportional) thresholding, the usual choice is to keep positive
  weights only.
- **Diagonal:** 0 in the Fisher z stacks (no self-loops), 1 in the r stacks. Zero it if you use r.
- **Covariates:** enter mean FD (in `subjects.tsv`) in every group model. Density thresholding is
  sensitive to overall connectivity strength, which motion drives. With more than one BOLD
  protocol, enter mean FD together with protocol (see the multiband point below).
- **Harmonization:** if you use ComBat or similar, check how many subjects each site has in the
  final sample. Site-level ComBat cannot estimate a site effect from one subject; harmonizing by
  scanner model or protocol, or pooling small sites, may be needed. Say which you did.
- **Missing regions:** nodes dropped by the node set (`nodes_dropped.tsv`) cannot be studied. Say
  so in the methods; without distortion correction these are mostly orbitofrontal and anterior
  temporal parcels.

## Settings

Defaults live in [`config/config.sh`](config/config.sh); override any of them in `config/local.sh`.

| setting | default | meaning |
|---|---|---|
| `SLURM_ACCOUNT`, `SLURM_QOS` | empty | SLURM account and QOS; empty uses your defaults |
| `MAX_PARALLEL` | 5 | array tasks running at once |
| `APPTAINER_MODULE` | `apptainer` | module that provides apptainer; empty if on PATH |
| `RAW_DIR` | `data/raw` | raw data, never modified; may sit outside the repository |
| `BIDS_DIR` | `output/bids_input` | what fMRIPrep reads |
| `TASK` | `rest` | BIDS task label of the resting runs |
| `ANAT_SUFFIXES` | `T1w` | anatomical images linked into the view |
| `LINK_FMAPS` | `y` | link fieldmaps so fMRIPrep can use them |
| `FS_LICENSE` | `licenses/freesurfer_license.txt` | FreeSurfer license |
| `FMRIPREP_TAG`, `FMRIPREP_DIGEST` | 25.2.7, pinned digest | fMRIPrep image |
| `XCPD_TAG`, `XCPD_DIGEST` | 26.2.0, pinned digest | XCP-D image |
| `OUTPUT_SPACE` | `MNI152NLin6Asym:res-2` | template and grid; must match the atlas |
| `FMRIPREP_IGNORE` | `slicetiming` | `--ignore` values; empty turns slice timing correction on |
| `RANDOM_SEED` | 20261029 | fMRIPrep seed (with `--skull-strip-fixed-seed`) |
| `ATLAS_NAME`, `ATLAS_DIR` | `MSB`, `output/atlas` | atlas for `--atlases`; empty `ATLAS_DIR` for a built-in atlas |
| `MIN_COVERAGE` | 0.5 | parcels with less of their volume inside the BOLD mask become NaN |
| `NUISANCE` | `36P` | confound model |
| `DESPIKE` | `y` | AFNI despiking before regression |
| `FD_THRESH` | 0.5 | censor frames with FD above this (mm) |
| `MIN_TIME` | 300 | drop runs with less clean data than this (s) |
| `LOWER_BPF`, `UPPER_BPF`, `BPF_ORDER` | 0.01, 0.08, 2 | band-pass (Hz) and Butterworth order |
| `SMOOTHING` | 0 | spatial smoothing FWHM (mm) |
| `MOTION_FILTER` | `none` | motion-trace filter before FD |
| `*_CPUS`, `*_MEM_GB`, `*_TOOL_MEM_MB`, `*_TIME` | 8 / 36 / 32000 / 24 h for fMRIPrep; 4 / 48 / 40000 / 3 h for XCP-D | SLURM resources and what the tool is told |
| `FMRIPREP_EXTRA_ARGS`, `XCPD_EXTRA_ARGS` | empty | any other flags, passed as written |

Fixed in the job scripts (change there if you must): fMRIPrep runs full FreeSurfer recon-all,
`--skull-strip-fixed-seed`, `--stop-on-first-crash`; XCP-D runs `--mode none`,
`--input-type fmriprep`, `--file-format nifti`, `--dummy-scans auto`, `--censor-between 0`,
`--output-type censored`, `--combine-runs n`, `--skip alff reho`, `--linc-qc y`.

## Why it is built this way

These are the decisions behind the defaults, with what else I considered and what each choice
costs. They were made for multi-site, multi-vendor data from an older clinical population that
moves more than healthy volunteers. If your data differ, some of them should change; see
[Adapting it to your data](#adapting-it-to-your-data).

### fMRIPrep followed by XCP-D
- **Chosen:** fMRIPrep for preprocessing and XCP-D for denoising and connectivity, both from
  containers.
  - They are the field standard for multi-site data and treat every vendor the same way.
  - ANTs registration copes better with atrophied older brains than SPM normalization.
  - XCP-D censors correctly: the regression is fit on low-motion frames only, and censored frames
    are interpolated only so the filter can run, then removed again.
  - XCP-D takes a custom atlas, reports how much of each parcel the scan covers, and writes a
    visual report per subject, which makes QC and exclusions auditable.
- **Considered:** CONN in MATLAB and SPM, which many labs know, and hand-written denoising after
  fMRIPrep. Hand-written denoising would redo what XCP-D already does and has benchmarked, with
  more room for subtle errors.
- **Cost:** results are not directly comparable with CONN-based analyses of the same data.

### Pinned containers, run on the cluster
- Images are pulled by digest, never by a floating tag, so the same software can be pulled years
  later. `containers/provenance.tsv` records each digest, the image checksum, and the pull date.
  Each tool's full `--help` is saved, so every flag can be checked against the exact build.
- Never upgrade mid-batch. If you must change a version, rerun everyone.
- I moved to **fMRIPrep 25.2.7** before processing anyone: versions 25.0.0 to 25.2.6 reconstruct
  the head-motion parameters inaccurately when motion is large, and those parameters drive both the
  denoising and the motion rules. When pinning, check the Docker Hub tags and the maintenance
  branch changelog; the GitHub releases page can lag behind.
- **XCP-D 26.2.0** had two months of community use when I pinned it.
- All heavy work runs on the cluster, so the data never leave approved storage, and TemplateFlow
  is pre-fetched so compute jobs work offline.
- **Cost:** with 8 threads, fMRIPrep is not bit-for-bit repeatable. The fixed seed and
  `--skull-strip-fixed-seed` reduce the variation, and full determinism would need one thread.

### Output space equal to the atlas grid
- **Why:** the BOLD data are written straight onto the grid the atlas is drawn on
  (MNI152NLin6Asym, 2 mm). XCP-D then uses the parcels as drawn, with an identity transform and
  no resampling of the labels.
- **Not chosen:** fMRIPrep's default template. It would have needed one more warp of the labels,
  which shifts parcel borders and costs the smallest parcels the most.
- **Cost:** no surface outputs. They can be added later by rerunning fMRIPrep, which reuses the
  FreeSurfer results.

### Full FreeSurfer recon-all
- **Why:** BOLD-to-T1w registration uses boundary-based registration (BBR), which is only as good
  as the white matter surface. In an older cohort, atrophy and large ventricles are common, and a
  registration error spreads into every edge of the matrix.
- **Not chosen:** `--fs-no-reconall`, which is faster but registers less accurately.
- **Cost:** about 4 hours of compute per subject.
- **QC:** the Euler number (`freesurfer_euler.py`) flags T1w images with many surface defects. In
  my data the flags followed one scanner make rather than failed scans; registration was normal,
  so nobody was excluded on that basis.

### No slice timing correction (by default)
- **The problem:** Philips DICOMs do not store slice timing, so converted Philips runs usually
  have no `SliceTiming`. Correcting only the other vendors would make processing differ by
  vendor, which is tied to site and protocol, exactly the variables you later harmonize on.
  Assuming a slice order is worse than not correcting.
- **Cost:** at TR 2.5 s, slices are up to 2.5 s apart. After a 0.01 to 0.08 Hz band-pass, with
  most resting power below about 0.05 Hz, the average 1.25 s offset weakens a correlation by
  roughly cos(2 pi x 0.03 x 1.25), about 3 percent, the same way for every subject on that
  protocol. Multiband data (TR about 1 s) are barely affected. Protocol enters the analysis
  anyway.
- **If every run in your data has `SliceTiming`, consider turning it on** (`FMRIPREP_IGNORE=""`).

### No distortion correction, when there are no fieldmaps
- Without fieldmaps there is nothing to correct with. Fieldmap-less correction needs the
  phase-encoding direction, which converted Philips runs often lack, and correcting only some
  vendors would again make processing differ by vendor.
- **Cost:** signal loss and distortion near the sinuses and ear canals (orbitofrontal cortex,
  temporal poles). This is the main reason some parcels lack signal; see the node set below.
- **If your data have fieldmaps,** the input view links them and fMRIPrep uses them.

### Denoising: 36 parameters with global signal regression
- **What:** despiking first; then 6 motion parameters, white matter, CSF, and the global signal,
  with their derivatives and squares (36 regressors); then a 0.01 to 0.08 Hz band-pass. No
  spatial smoothing.
- **Why:** patients often move more than controls (tremor adds motion in Parkinson's disease).
  Residual motion inflates short-range and weakens long-range connectivity, which biases graph
  measures. In published benchmarks, 36P with censoring is among the best at removing motion
  effects (Ciric et al. 2017; Parkes et al. 2018).
- **Global signal regression** was my choice because the graphs are thresholded by density, which
  keeps the strongest edges by rank. The overall shift that GSR causes then matters less than its
  motion benefit.
- **No smoothing:** averaging within a parcel already pools voxels, and smoothing would leak
  signal across parcel borders, especially into small subcortical and cerebellar parcels.
- **Not chosen:**
  - aCompCor without GSR: weaker motion removal in the benchmarks.
  - ICA-AROMA: a third tool to pin (it left fMRIPrep), and less proven on TR 1 s multiband data.
- **Cost:** GSR creates negative edges, some of them artificial. An aCompCor sensitivity
  analysis only needs XCP-D rerun.
- **XCP-D runs with `--mode none` and every option written out.** The preset modes change
  several defaults silently; `linc` mode, for example, sets the FD threshold to 0 (no censoring)
  and smooths at 6 mm.

### Censoring and exclusion rules
- **Rules:**
  - frames with FD over 0.5 mm are removed, not interpolated;
  - a run with under 5 minutes of clean data is dropped;
  - a subject with mean FD over 0.55 mm is excluded;
  - any single movement over 5 mm triggers a visual review, not an automatic exclusion.
- **Why these thresholds:** a strict threshold (0.2 mm) would push many patients scanned at TR
  2.5 s under the minimum-data rule. The lenient threshold keeps more people and relies on 36P
  with GSR for the rest, and QC-FC then checks whether that was enough. In my data it was:
  residual motion effects on the edges were small.
- **Multiband runs get the same rules.**
  - At TR about 1 s, breathing makes the motion traces oscillate without the head moving, which
    raises mean FD. Those oscillations are mostly far below 0.5 mm, so multiband runs actually
    lose fewer frames.
  - **Not chosen:** a stricter, TR-scaled threshold for multiband, which would remove
    breathing-driven frames that are not head motion; and low-pass filtering of the motion
    traces (Gratton et al. 2020), which also smooths real head jerks and would need its own,
    stricter threshold.
  - `fmriprep_group_qc.py` reports FD with and without that filter, so you can see the
    breathing effect in your own data.
  - **Cost:** mean FD is partly a marker of protocol, so enter mean FD together with protocol.
- **Fix the rules before processing anyone** and apply them by script, so that no exclusion
  depends on looking at the results.

### Atlas packaging and the coverage threshold
- **Labels:** the atlas is used from a corrected copy, never edited in place. The packaging
  script rebuilds hemisphere labels from each parcel's position and keeps the original names in
  a column. Anyone comparing with projects that used the original files needs that column.
- **Coverage threshold 0.5:** a parcel counts as present in a subject only if at least half its
  voxels fall inside that subject's BOLD brain mask. Below that, its signal comes from too few
  voxels, or from the edge of the scan, to trust. XCP-D then writes NaN for it.
- Very small parcels (under about 50 voxels at 2 mm) give noisy signals and are the first to
  fall under the threshold; the packaging script lists them.

### One node set for every subject
- **Why:** graph measures compare networks node by node, so every subject needs the same nodes.
  When a parcel has no usable signal in a subject, there are three ways out: drop the parcel for
  everyone, drop the subject, or fill in the missing values.
- **The rule:** keep the parcels valid in at least 99 percent of the subjects who passed motion
  QC, then drop the subjects still missing any kept parcel.
- **Options I compared** (`nodeset_rule.tsv` shows them for your data):

| option | what it costs |
|---|---|
| **parcels valid in at least 99 percent (chosen)** | loses the parcels in the signal dropout and a small share of subjects |
| parcels valid in every subject | keeps everyone, but one subject with a cut-off cerebellum or vertex removes those parcels for all; in my data it lost basal ganglia and amygdala parcels that matter for a Parkinson's question |
| parcels valid in at least 95 percent | keeps more parcels but drops many more subjects, unevenly by scanner |
| lower coverage threshold (0.25) | needs an XCP-D rerun, and the extra parcels get time series from as little as a quarter of their voxels, mostly in the dropout |
| fill in missing values | invents connectivity where the signal is really missing; density thresholding then treats those values like measured edges |

- **Why 99 percent:**
  - most dropped parcels are ones whose signal cannot be trusted anyway (orbitofrontal and
    temporal pole dropout);
  - nothing is rerun and nothing is filled in, so every value in the group matrices is a measured
    correlation;
  - most of the sample is kept.
- **Cost:** results cannot speak to the dropped regions. Say so in the methods. Check
  whether the dropped subjects cluster by scanner or site (`group_connectivity_qc.py` does this);
  in my data they clustered by site, but not by any clinical variable.

### Input fixes through a view of links
- Fixes (a swapped T1w, a missing session level, a missing `TaskName`) are made in a view of
  symlinks rather than by copying or renaming raw files. Raw data stay untouched, every link
  traces back to its raw file, and nothing large is duplicated.
- The fixes live in small tables (`cohort/anat_overrides.tsv`, `cohort/input_exclusions.tsv`) that
  say what was changed and why.
- Only the T1w goes in by default. Extra anatomical scans such as FLAIR or T2w refine only the
  pial surface, which a volume-based analysis does not use, and if only some subjects have them,
  processing would differ between subjects.

### Harmonization belongs to the analysis
- Site and scanner effects on connectivity are real. But harmonizing inside preprocessing would
  fix one choice of batch variable and protected covariates into every later analysis, and could
  not be undone.
- So the matrices come unharmonized, and the scanner, protocol, and motion columns needed for
  harmonization are in the QC tables.

### Fisher z
- z = arctanh(r), with r clipped to plus or minus (1 - 1e-7) so nothing becomes infinite. The
  diagonal is 0, which graph tools read as no self-loop.
- Per-subject matrices keep every parcel, with blanks for missing ones, so a different node set
  later needs only the group step.

### Quality control that ends up in the methods
- **Visual review** of every pilot subject and every flagged subject (motion spike, low Dice, low
  Euler number).
- **QC-FC:** across subjects, the partial correlation of each edge with mean FD, adjusting for age
  and sex, then also protocol and site (Power et al. 2012; Parkes et al. 2018). Report the share of
  edges related to motion after FDR correction, and the distance dependence. A small negative
  distance dependence is the known pattern after GSR (Ciric et al. 2017).
- **Exclusion bias:** compare excluded and included subjects on clinical and scanner variables.
  A cohort with no control group has no group to compare motion against, so check whether motion
  tracks clinical severity instead.
- **Records:** I kept a decision record for every choice, a processing log for every run, and one
  row per excluded subject. [docs/RECORD_KEEPING.md](docs/RECORD_KEEPING.md) has the templates.
  It is what made the methods section easy to write.

## Adapting it to your data
- **Atlas:** package yours with `make_bids_atlas.py` or use a built-in XCP-D atlas, and set
  `OUTPUT_SPACE` to its template and resolution.
- **Slice timing:** turn it on if every run has `SliceTiming` (`FMRIPREP_IGNORE=""`).
- **Fieldmaps:** linked by default (`LINK_FMAPS=y`); fMRIPrep uses them automatically.
- **Healthy volunteers or children:** the motion thresholds were chosen for a patient cohort
  scanned at TR 2.5 s. A stricter `FD_THRESH` (for example 0.2 to 0.3 mm) may fit better; check
  the minimum-data rule with `fmriprep_group_qc.py` before committing.
- **Memory:** size XCP-D for your longest run. 20 GB was not enough for 600-volume runs on the
  2 mm grid.
- **One run per subject:** the group scripts expect one resting run per subject and stop if they
  find more. XCP-D itself handles several runs (`--combine-runs`), but the group steps would need
  changes.
- **Cluster:** set `SLURM_ACCOUNT`, `SLURM_QOS`, `APPTAINER_MODULE`, and `MAX_PARALLEL` in
  `config/local.sh`.

## Repository layout

```
config/config.sh             all settings, with my defaults
config/local.sh              your overrides (ignored by git; you create it)
config/templates/            empty per-subject tables to copy into cohort/
cohort/                      subject lists, fixes, exclusions, covariates (ignored by git)
scripts/hpc/                 cluster steps: 00 check, 01 containers, 02 input view,
                             03 fMRIPrep, 04 XCP-D, submit.sh, common.sh
scripts/atlas/               make_bids_atlas.py
scripts/inventory/           inventory.py, make_checksums.py
scripts/qc/                  fMRIPrep, XCP-D, FreeSurfer, and connectivity group QC;
                             raw motion screen; report figure renderer
scripts/post/                make_fisherz.py (per subject, node set, group stacks)
docs/TROUBLESHOOTING.md      problems I hit, and how the scripts now avoid them
docs/RECORD_KEEPING.md       templates for decisions, processing log, exclusions
tests/                       end-to-end tests of the Python steps on synthetic data
```

## Testing
```bash
python -m unittest discover -s tests -v
```
The tests build a toy atlas and fake fMRIPrep and XCP-D outputs, then run the atlas packaging,
the QC scripts, the Fisher z and node-set steps, and the group QC, checking the numbers. They need
no imaging data and run in under a minute. Before publishing, I also reran the group steps of this
repository on my real project outputs and compared them with the originals.

## Citing
If you use this pipeline, please cite the paper it was written for (reference to be added) and
this repository ([CITATION.cff](CITATION.cff)). Please also cite the tools; fMRIPrep and XCP-D
write a methods boilerplate with their full reference lists into their output folders, and it is
the best source for the methods section. Key references:
- Esteban O et al. (2019) fMRIPrep: a robust preprocessing pipeline for functional MRI. Nat
  Methods 16:111-116.
- Mehta K et al. (2024) XCP-D: a robust pipeline for the post-processing of fMRI data. Imaging
  Neuroscience 2:1-26.
- Ciric R et al. (2017) Benchmarking of participant-level confound regression strategies for the
  control of motion artifact in studies of functional connectivity. NeuroImage 154:174-187.
- Parkes L et al. (2018) An evaluation of the efficacy, reliability, and sensitivity of motion
  correction strategies for resting-state functional MRI. NeuroImage 171:415-436.
- Power JD et al. (2012) Spurious but systematic correlations in functional connectivity MRI
  networks arise from subject motion. NeuroImage 59:2142-2154.
- Satterthwaite TD et al. (2013) An improved framework for confound regression and filtering for
  control of motion artifact. NeuroImage 64:240-256.
- Gratton C et al. (2020) Removal of high frequency contamination from motion estimates in
  single-band fMRI saves data without biasing functional connectivity. NeuroImage 217:116866.
- Fair DA et al. (2020) Correction of respiratory artifacts in MRI head motion estimates.
  NeuroImage 208:116400.
- Greve DN, Fischl B (2009) Accurate and robust brain image alignment using boundary-based
  registration. NeuroImage 48:63-72.
- Rosen AFG et al. (2018) Quantitative assessment of structural image quality. NeuroImage
  169:407-418.
- van den Heuvel MP et al. (2017) Proportional thresholding in resting-state fMRI functional
  connectivity networks and consequences for patient-control connectome studies. NeuroImage
  152:437-449.
- The papers for your atlas. Mine combined Schaefer et al. (2018) Cereb Cortex 28:3095-3114,
  Tian et al. (2020) Nat Neurosci 23:1421-1432, and Buckner et al. (2011) J Neurophysiol
  106:2322-2345.

## License and contact
The code is released under the MIT License ([LICENSE](LICENSE)). fMRIPrep, XCP-D, FreeSurfer, and
any atlas you use come under their own licenses and terms.

Questions, problems, or improvements: please open an issue on this repository.
