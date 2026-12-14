# Troubleshooting

Problems I hit while running this pipeline, and what the scripts now do about them. Versions:
fMRIPrep 25.2.7, XCP-D 26.2.0, Apptainer 1.4, on a SLURM cluster.

## fMRIPrep: a parallel job crashes copying fsaverage
**Symptom.** In the first array, one task stopped after a minute while the others ran normally.
The crash file says:
```
File ".../niworkflows/interfaces/bids.py", line ..., in _run_interface
    shutil.rmtree(dest)
OSError: [Errno 39] Directory not empty: '.../sourcedata/freesurfer/fsaverage/label'
```
**Cause.** All subjects share one FreeSurfer subjects folder. On first use, fMRIPrep copies
fsaverage into it, and if it finds an incomplete copy it deletes it and copies again. Two jobs that
start in the same second race: one sees the other's half-written copy, tries to delete it while
it is still being written, and crashes. The deleted files stay deleted, and later recon-all
replaces the damaged copy with a link to the container's own fsaverage.

**Fix (in `03_fmriprep.sbatch`).** Every job makes that link up front:
`sourcedata/freesurfer/fsaverage -> /opt/freesurfer/subjects/fsaverage`. Making a link is
all-or-nothing, so parallel jobs cannot leave it half done, and fMRIPrep never copies. If a real
fsaverage folder is already there, the job stops and asks you to look rather than deleting it.

**Note.** The link only resolves inside the container. Seen from outside (for example over an SMB
share from Windows), a broken link may not show up at all. List it from the cluster with `ls -la`.

## XCP-D: every run stops on a missing atlas description file
**Symptom.** With a custom atlas, XCP-D writes every output and then fails at the last step:
```
FileNotFoundError: Atlas description file not found: /project/output/atlas/atlas-<name>_description.json
```
**Cause.** XCP-D 26.2.0 needs `atlas-<name>_description.json` at the root of an external atlas
dataset. It only checks that the file exists and copies it; the documentation does not list it.

**Fix.** `scripts/atlas/make_bids_atlas.py` writes it. Before using a custom atlas with another
XCP-D version, check every file that version reads from an atlas dataset (`xcp_d/utils/atlas.py`),
not only the ones the documentation names. The other requirements: `DatasetType: derivative` in
`dataset_description.json`, files named `tpl-<template>/tpl-<template>_atlas-<name>[_res-<res>]_dseg.*`,
and `index` and `name` columns in the TSV.

## XCP-D: a multiband run runs out of memory, then hangs until the time limit
**Symptom.** A 600-volume run (TR 1 s) stops logging and sits in `squeue` as RUNNING until SLURM
cancels it. No status line is written. The log ends with:
```
concurrent.futures.process.BrokenProcessPool: A process in the process pool was terminated abruptly ...
error: Detected 1 oom_kill event in StepId=... Some of the step tasks have been OOM Killed.
```
**Cause.** XCP-D starts several steps at once that each load the whole denoised run. A 600-volume
run on the 2 mm grid is about 2.5 times the size of a 240-volume run, and together they passed the
20 GB limit. The kernel killed one worker, and nipype's process pool does not recover from that:
it waits forever.

**Fix.** `XCPD_MEM_GB=48` with `XCPD_TOOL_MEM_MB=40000` (kept below the SLURM limit so nipype's
own scheduling has headroom), and a 3-hour time limit so a hang costs less. Size memory for the
longest run in the data set, not the typical one.

**Spotting it.** A job that has not logged for 30 minutes while RUNNING is probably this hang;
look for BrokenProcessPool, `scancel` it, and raise the memory. When checking a finished array,
compare `logs/xcpd_status.tsv` against the subject list: a task killed by SLURM never writes its
status line (`xcpd_group_qc.py` treats such subjects as not processed).

## XCP-D: censoring silently off
**Cause.** The preset modes change defaults. `--mode linc` sets the FD threshold to 0 (no
censoring) and smooths at 6 mm.
**Fix.** `04_xcpd.sbatch` runs `--mode none` and writes out every option.

## fMRIPrep: inaccurate motion parameters with large motion
fMRIPrep 25.0.0 to 25.2.6 reconstruct the head-motion parameters inaccurately when motion is large,
and those parameters drive both denoising and the FD rules. Use 25.2.7 or later. When pinning a
version, check the Docker Hub tags and the maintenance branch changelog; the GitHub releases page
can lag behind.

## Smaller things
- **FreeSurfer license with Windows line endings.** If the license was copied from Windows,
  convert it (`dos2unix`). `00_check_env.sh` warns about this.
- **Spaces in the project path.** FreeSurfer does not tolerate them. The containers see the
  repository at `/project`, which sidesteps the problem, so the real path may contain spaces.
- **TMPDIR pointing nowhere.** On some login nodes `TMPDIR` names a folder that does not exist,
  and apptainer then drops a `tmp/` folder into the current directory. `common.sh` points it at
  `work/tmp` instead.
- **"No runs survived high-motion outlier scrubbing".** Not a bug: the run has less than
  `MIN_TIME` of clean data. Record it in `cohort/exclusions.tsv` with stage `xcpd`.
- **Reading outputs over a network share.** Reads are slow; the QC scripts take `--workers` to read
  many subjects in parallel. Checksumming over SMB can hit transient I/O errors under load;
  `make_checksums.py` retries and lists anything that still fails.
