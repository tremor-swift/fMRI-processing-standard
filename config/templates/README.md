# Per-subject tables

Copy these into `cohort/` (ignored by git) and fill them in for your data set:
```bash
mkdir -p cohort && cp config/templates/*.tsv cohort/
```
All three are tab-separated with the header row shown. Never commit the filled-in copies: they
name individual subjects.

## input_exclusions.tsv
Subjects that cannot be processed at all. Step 02 leaves them out of the input view. Also add a
row with stage `input` to `exclusions.tsv`.

| subject | reason |
|---|---|
| sub-0042 | no T1w acquired; both anatomical files are T2 FLAIR |

## anat_overrides.tsv
Link a different raw file as a subject's anatomical image, for example when T1w and FLAIR were
swapped at conversion. `source` is the path under `RAW_DIR` without extension; `bids_name` is the
file name to use in the view, without extension. Check the sidecar (TR, TE, TI) before trusting
a file name.

| subject | source | bids_name | reason |
|---|---|---|---|
| sub-0017 | sub-0017/anat/sub-0017_FLAIR | sub-0017_T1w | T1w and FLAIR swapped; sidecar of the _FLAIR file says 3D T1-weighted (TR 7.2 ms, TI 0.4 s) |

## exclusions.tsv
One row per excluded subject, for the methods and for the group scripts, which read the `stage`
column. Rows with stage `coverage` come from `exclusions_to_append.tsv`, written by
`make_fisherz.py group`.

| subject_id | session | stage | reason | metric | value | threshold | date | decided_by |
|---|---|---|---|---|---|---|---|---|
| sub-0042 | | input | no T1w acquired | n_T1w_images | 0 | 1 | 2026-01-15 | PI |
| sub-0103 | | xcpd | under 5 minutes of clean data after censoring FD > 0.5 mm | retained_s | 270.0 | 300 | 2026-02-01 | rule |
| sub-0221 | | group_qc | mean FD over 0.55 mm | mean_fd_mm | 0.71 | 0.55 | 2026-02-01 | rule |
