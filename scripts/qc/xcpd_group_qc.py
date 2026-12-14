"""Group QC of the XCP-D outputs: censoring, registration quality, and parcel coverage.

Reads each subject's LINC QC table (*_desc-linc_qc.tsv) and parcel coverage table
(*_atlas-<atlas>_stat-coverage_bold.tsv), the XCP-D exit codes from logs/xcpd_status.tsv (written by
04_xcpd.sbatch; optional), and scanner and motion columns from the fMRIPrep group QC table (optional).

Writes to <out>:
- xcpd_group_qc.tsv: one row per subject, including the ones XCP-D did not process.
  Registration Dice below Q1 - 3 IQR is flagged for a look at the report.
- parcel_coverage.tsv: subjects x parcels, fraction of each parcel inside the BOLD brain mask.
- parcel_coverage_summary.tsv: per parcel, how many processed subjects keep it (coverage at or above
  --min-coverage), and its median and lowest coverage.
- nodeset_rule.tsv: what the node-set rule (keep parcels valid in at least X percent of subjects,
  then drop subjects missing any kept parcel) does at several X, so the choice can be made with
  the numbers in front of you. The pool leaves out the subjects in the exclusions file (except its
  "coverage" rows), as make_fisherz.py group does.

Assumes one resting-state run per subject (the script stops if it finds more).

Usage, from the repository root:
  python scripts/qc/xcpd_group_qc.py [--atlas MSB] [--xcpd-dir output/xcp_d] [--out output/qc/xcpd_group]
"""
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

LINC_COLS = ['mean_fd', 'mean_fd_post_censoring', 'num_dummy_volumes', 'num_censored_volumes',
             'num_retained_volumes', 'mean_dvars_initial', 'mean_dvars_final',
             'fd_dvars_correlation_initial', 'fd_dvars_correlation_final',
             'coreg_dice', 'coreg_correlation', 'norm_dice', 'norm_correlation']
FMRIPREP_COLS = {'manufacturer': 'manufacturer', 'model': 'model', 'mb_factor': 'mb_factor', 'TR': 'TR',
                 'n_vols': 'n_vols', 'max_fd': 'max_fd', 'pct_censored': 'pct_censored',
                 'retained_s': 'retained_s_fmriprep', 'passes_min_time': 'passes_min_time',
                 'mean_fd_over_limit': 'mean_fd_over_limit', 'needs_visual_review': 'needs_visual_review'}
PCTS = [90, 95, 97.5, 99, 100]


def find_atlas_tsv(name: str, given, search) -> Path:
    if given:
        return Path(given)
    for d in search:
        hits = sorted(Path(d).glob(f'**/*atlas-{name}_*dseg.tsv')) if Path(d).is_dir() else []
        if hits:
            return hits[0]
    sys.exit(f'No label table for atlas {name} under {", ".join(map(str, search))}. Pass --atlas-tsv.')


def one_file(sub_dir: Path, pattern: str):
    hits = sorted(sub_dir.glob(f'**/func/{pattern}'))
    if len(hits) > 1:
        raise RuntimeError(f'{sub_dir.name}: {len(hits)} files match {pattern}; this script assumes one run per subject.')
    return hits[0] if hits else None


def one_subject(xcpd: Path, atlas: str, sub: str):
    qc_f = one_file(xcpd / sub, '*_desc-linc_qc.tsv')
    cov_f = one_file(xcpd / sub, f'*_atlas-{atlas}_stat-coverage_bold.tsv')
    if qc_f is None or cov_f is None:
        return {'subject': sub, 'xcpd_outputs': False}, None
    qc = pd.read_csv(qc_f, sep='\t')
    row = {'subject': sub, 'xcpd_outputs': True, **qc.iloc[0][[c for c in LINC_COLS if c in qc.columns]].to_dict()}
    cov = pd.read_csv(cov_f, sep='\t').set_index('Node')['coverage'].rename(sub)
    return row, cov


def outlier_low(x: pd.Series, k: float) -> pd.Series:
    """True where x is below Q1 - k * IQR (Tukey fence on the low side)."""
    q1, q3 = x.quantile([0.25, 0.75])
    return x < q1 - k * (q3 - q1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--atlas', default='MSB', help='atlas name, as given to XCP-D --atlases')
    ap.add_argument('--atlas-tsv', default=None, help='atlas label table (default: found under the XCP-D '
                    'output or output/atlas)')
    ap.add_argument('--xcpd-dir', type=Path, default=Path('output/xcp_d'))
    ap.add_argument('--fmriprep-qc', type=Path, default=Path('output/qc/fmriprep_group/fmriprep_group_qc.tsv'))
    ap.add_argument('--status', type=Path, default=Path('logs/xcpd_status.tsv'))
    ap.add_argument('--subjects', type=Path, default=None,
                    help='subject list (default: subjects fMRIPrep finished, else every sub-* folder)')
    ap.add_argument('--exclusions', type=Path, default=Path('cohort/exclusions.tsv'))
    ap.add_argument('--min-coverage', type=float, default=0.5, help='the --min-coverage XCP-D ran with')
    ap.add_argument('--dice-k', type=float, default=3.0, help='IQR multiple for the low Dice fence')
    ap.add_argument('--out', type=Path, default=Path('output/qc/xcpd_group'))
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()

    fq = pd.read_csv(a.fmriprep_qc, sep='\t') if a.fmriprep_qc.exists() else None
    if a.subjects:
        subs = [f'sub-{s.strip().removeprefix("sub-")}' for s in a.subjects.read_text().splitlines() if s.strip()]
    elif fq is not None:
        subs = fq.loc[fq['fmriprep_done'].astype(bool), 'subject'].tolist()
    else:
        subs = sorted(p.name for p in a.xcpd_dir.glob('sub-*') if p.is_dir())
    print(f'Collecting XCP-D QC for {len(subs)} subjects, atlas {a.atlas}.')

    with ThreadPoolExecutor(a.workers) as ex:
        results = list(ex.map(lambda s: one_subject(a.xcpd_dir, a.atlas, s), subs))
    df = pd.DataFrame([r for r, _ in results])
    covs = [c for _, c in results if c is not None]
    if not covs:
        sys.exit(f'No coverage tables for atlas {a.atlas} under {a.xcpd_dir}.')
    cov = pd.concat(covs, axis=1).T
    cov.index.name = 'subject'

    df['xcpd_ok'] = df['xcpd_outputs'].astype(bool)
    if a.status.exists():
        status = pd.read_csv(a.status, sep='\t', header=None, names=['time', 'subject', 'job', 'exit_code'])
        status = status.sort_values('time').groupby('subject').tail(1).set_index('subject')
        df['xcpd_job'] = df['subject'].map(status['job'])
        df['xcpd_exit_code'] = df['subject'].map(status['exit_code'])
        # A task SLURM killed (time or memory) never writes its status line: not ok, even with outputs.
        df['xcpd_ok'] &= df['xcpd_exit_code'].eq(0)
    if fq is not None:
        cols = {k: v for k, v in FMRIPREP_COLS.items() if k in fq.columns}
        df = fq[['subject', *cols]].rename(columns=cols).merge(df, on='subject', how='right')
    if {'num_retained_volumes', 'TR'} <= set(df.columns):
        df['retained_s'] = df['num_retained_volumes'] * df['TR']

    atlas = pd.read_csv(find_atlas_tsv(a.atlas, a.atlas_tsv, [a.xcpd_dir / 'sourcedata' / 'atlases', Path('output/atlas')]),
                        sep='\t')
    missing = set(atlas['name']) - set(cov.columns)
    if missing:
        sys.exit(f'Coverage tables lack {len(missing)} atlas parcels, e.g. {sorted(missing)[:5]}; wrong atlas table?')
    cov = cov[atlas['name'].tolist()]

    ok = df['xcpd_ok']
    df['n_parcels_below_cov'] = df['subject'].map((cov < a.min_coverage).sum(axis=1))
    for col in ['coreg_dice', 'norm_dice']:
        if col in df.columns:
            df[f'{col}_outlier'] = False
            df.loc[ok, f'{col}_outlier'] = outlier_low(df.loc[ok, col], a.dice_k)

    a.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out / 'xcpd_group_qc.tsv', sep='\t', index=False, float_format='%.4f')
    cov.to_csv(a.out / 'parcel_coverage.tsv', sep='\t', float_format='%.4f')

    okcov = cov.loc[[s for s in df.loc[ok, 'subject'] if s in cov.index]]
    valid = okcov >= a.min_coverage
    keep_cols = ['index', 'name'] + [c for c in ['structure', 'network_label', 'hemisphere', 'n_voxels', 'n_voxels_2mm']
                                     if c in atlas.columns]
    summ = atlas[keep_cols].copy()
    summ['n_subjects'] = len(okcov)
    summ['n_valid'] = valid.sum(axis=0).to_numpy()
    summ['pct_valid'] = 100 * summ['n_valid'] / len(okcov)
    summ['median_coverage'] = okcov.median(axis=0).to_numpy()
    summ['min_coverage'] = okcov.min(axis=0).to_numpy()
    summ.to_csv(a.out / 'parcel_coverage_summary.tsv', sep='\t', index=False, float_format='%.4f')

    excluded = set()
    if a.exclusions.exists():
        excl = pd.read_csv(a.exclusions, sep='\t', dtype=str)
        excluded = set(excl.loc[excl['stage'] != 'coverage', 'subject_id'])
    pool = valid.loc[[s for s in valid.index if s not in excluded]]
    pct_pool = 100 * pool.mean(axis=0)
    rows = []
    for pct in PCTS:
        keep = (pct_pool >= pct).to_numpy()
        miss = (~pool.loc[:, keep]).sum(axis=1)
        rows.append({'min_pct_subjects': pct, 'n_subjects_in_pool': len(pool), 'n_parcels_kept': int(keep.sum()),
                     'n_parcels_dropped': int((~keep).sum()),
                     'n_subjects_missing_a_kept_parcel': int((miss > 0).sum()),
                     'n_subjects_left': int((miss == 0).sum())})
    rule = pd.DataFrame(rows)
    rule.to_csv(a.out / 'nodeset_rule.tsv', sep='\t', index=False)
    print(f'Wrote tables for {int(ok.sum())} processed and {int((~ok).sum())} unprocessed subjects to {a.out}.')
    print(f'Parcels per subject under coverage {a.min_coverage:g}: median '
          f'{df.loc[ok, "n_parcels_below_cov"].median():.0f}, max {df.loc[ok, "n_parcels_below_cov"].max():.0f}.')
    print('Node-set rule at several thresholds (pool excludes non-coverage exclusions):')
    print(rule.to_string(index=False))


if __name__ == '__main__':
    main()
