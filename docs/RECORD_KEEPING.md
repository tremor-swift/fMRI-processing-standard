# Record keeping

The records I kept while running this pipeline, and templates for them. They are what made the
methods section and the exclusion table easy to write, and they let anyone check later why a
setting was chosen or a subject left out. Keep the filled-in records with the project, not in a
public copy of this repository, if they name subjects.

Plain language, ISO 8601 dates.

## Layout
```
docs/
  PROCESSING_LOG.md           append-only, newest at the bottom
  SUBJECT_FLOW.md             N at each stage
  DATA_INVENTORY.md           what data you have, where, under which agreement
  decisions/NNNN-short-title.md
  troubleshooting/YYYY-MM-DD-short-title.md
cohort/exclusions.tsv         one row per excluded subject (see config/templates/README.md)
logs/                         raw job output: <jobname>_<jobid>_<arrayid>.log
```
Every derivatives folder also gets a `README.md` and a `dataset_description.json` with
`GeneratedBy` (the scripts here write them).

## Processing log entry
```
### YYYY-MM-DD  <short title>
- Who: <person>
- Dataset / subjects: <dataset, subject list file, N>
- Code: <repo>@<commit hash>
- Software: <tool and version; container image and digest>
- Script / command: <path; key flags inline>
- Parameters: <non-default only, or path to config file>
- Seeds / threads: <if relevant>
- Compute: <where; SLURM job IDs>
- Inputs: <paths>
- Outputs: <paths>
- Result: <N completed, N failed; QC summary>
- Decisions: <links to decisions/>
- Issues: <links to troubleshooting/, or "none">
```

## Decision record
```
# NNNN: <title>
Date: YYYY-MM-DD
Status: proposed | accepted | superseded by NNNN

## Context
What needs deciding and what the downstream analysis requires.

## Options
Each option: what it is, pros, cons.

## Decision
What was chosen and why.

## Consequences
What changes, what is given up, what to watch for.

## References
Papers and docs.
```
Decide the rules that exclude subjects (motion thresholds, minimum clean time) before processing
anyone, and record them as accepted before the batch runs. A rule decided after seeing the data
(such as the node set) should say so.

## Troubleshooting note
```
# <short title>
Date: YYYY-MM-DD

## Symptom
## Key error line (verbatim)
## Environment
Machine, software versions, job ID.
## Cause
## Fix
## Prevention
```

## Subject flow
`SUBJECT_FLOW.md`, one row per stage: stage | N in | excluded | main reasons | N out.
For example: raw data, input check, fMRIPrep, XCP-D minimum clean time, group QC, node set.

## Data inventory entry
dataset | source and version or download date | agreement (DUA, IRB) | locations | checksum
manifest | contact

## Rules
- Log during the work, not after.
- Never edit past log entries. Correct them with a new dated entry that points to the old one.
- Superseded decisions stay in place with their status updated.
- A fix that took more than 15 minutes gets a troubleshooting note.
