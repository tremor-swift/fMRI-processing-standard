"""Fisher z connectivity matrices from the XCP-D Pearson matrices, per subject and as group stacks.

Two steps:

  subjects  One Fisher z matrix per subject, with every atlas parcel. Parcels under the coverage
            threshold stay as n/a rows and columns, so a different node set later needs only the
            group step. Written as a BIDS-style derivative that mirrors the XCP-D folders.
  group     Group stacks restricted to one node set: the parcels valid (coverage at or above the
            threshold) in at least --min-pct percent of the subjects in the pool. The pool is every
            converted subject minus the exclusions file, except its "coverage" rows. Subjects
            missing any kept parcel are left out and listed. Writes .npy and .mat stacks, node and
            subject tables, and ready-to-append exclusion rows to <out>/group/<name>/.

z = arctanh(r), with r clipped to +-(1 - 1e-7) so nothing becomes infinite. The diagonal is 0
(graph tools read that as "no self-loop"). No thresholding and no harmonization happen here; both
belong to the analysis.

Assumes one resting-state run per subject (the script stops if it finds more).

Usage, from the repository root:
  python scripts/post/make_fisherz.py subjects [--atlas MSB] [--xcpd-dir output/xcp_d] [--out output/connectivity]
  python scripts/post/make_fisherz.py group --min-pct 99 [--exclusions cohort/exclusions.tsv] [--name cov50-pct99]
Run with --help for every option.
"""
import argparse
import datetime
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import savemat

CLIP = 1 - 1e-7
SUBJECT_COLS = ['manufacturer', 'model', 'mb_factor', 'TR', 'mean_fd', 'num_retained_volumes', 'retained_s']
EXCLUSION_COLS = ['subject_id', 'session', 'stage', 'reason', 'metric', 'value', 'threshold', 'date', 'decided_by']


def code_version(given: str = None) -> str:
    if given:
        return given
    try:
        return subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=Path(__file__).resolve().parent,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return 'unknown'


def find_atlas_tsv(name: str, given, search) -> Path:
    if given:
        return Path(given)
    for d in search:
        hits = sorted(Path(d).glob(f'**/*atlas-{name}_*dseg.tsv')) if Path(d).is_dir() else []
        if hits:
            return hits[0]
    sys.exit(f'No label table for atlas {name} under {", ".join(map(str, search))}. Pass --atlas-tsv.')


def fisher_z(r: np.ndarray) -> np.ndarray:
    z = np.arctanh(np.clip(r, -CLIP, CLIP))
    valid = ~np.isnan(r).all(axis=1)  # uncovered parcels are NaN across the whole row
    z[np.diag_indices_from(z)] = np.where(valid, 0.0, np.nan)
    return z


def one_subject(xcpd: Path, out: Path, sub: str, atlas: str, names: list) -> dict:
    srcs = sorted((xcpd / sub).glob(f'**/func/*_atlas-{atlas}_stat-pearsoncorrelation_relmat.tsv'))
    if len(srcs) != 1:
        raise RuntimeError(f'{sub}: expected one correlation matrix for atlas {atlas}, found {len(srcs)}. '
                           'This step assumes one resting-state run per subject.')
    src = srcs[0]
    r = pd.read_csv(src, sep='\t', index_col=0)
    assert list(r.index) == names and list(r.columns) == names, f'{sub}: node order differs from the atlas table'
    a = r.to_numpy(dtype=float)
    assert np.allclose(a, a.T, equal_nan=True), f'{sub}: matrix is not symmetric'
    z = fisher_z(a)
    rel = src.relative_to(xcpd)
    dst = out / rel.parent / src.name.replace('stat-pearsoncorrelation', 'stat-fisherz')
    dst.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(z, index=names, columns=names).rename_axis('Node').to_csv(dst, sep='\t', float_format='%.6f', na_rep='n/a')
    meta_src = src.with_suffix('.json')
    meta = json.loads(meta_src.read_text()) if meta_src.exists() else {}
    meta.update({
        'RelationshipMeasure': 'Fisher z-transformed Pearson correlation, z = arctanh(r)',
        'Description': f'arctanh of the XCP-D Pearson correlation, r clipped to +-{CLIP} first; '
                       'diagonal set to 0; n/a rows and columns are parcels under the coverage threshold.',
        'Sources': [f'bids:xcp_d:{rel.as_posix()}'],
        'ValidDiagonal': False,
    })
    dst.with_suffix('.json').write_text(json.dumps(meta, indent=2) + '\n')
    offdiag = a[~np.eye(len(a), dtype=bool)]
    return {'subject': sub, 'file': dst.relative_to(out).as_posix(),
            'n_nan_parcels': int(np.isnan(a).all(axis=1).sum()),
            'max_abs_r_offdiag': float(np.nanmax(np.abs(offdiag)))}


def run_subjects(args):
    xcpd, out = args.xcpd_dir, args.out
    atlas_tsv = find_atlas_tsv(args.atlas, args.atlas_tsv, [xcpd / 'sourcedata' / 'atlases', Path('output/atlas')])
    names = pd.read_csv(atlas_tsv, sep='\t')['name'].tolist()
    if args.subjects:
        subs = [f'sub-{s.strip().removeprefix("sub-")}' for s in args.subjects.read_text().splitlines() if s.strip()]
    elif args.xcpd_qc and args.xcpd_qc.exists():
        qc = pd.read_csv(args.xcpd_qc, sep='\t')
        subs = qc.loc[qc['xcpd_ok'].astype(bool), 'subject'].tolist()
    else:
        subs = sorted(p.name for p in xcpd.glob('sub-*') if p.is_dir())
    print(f'Fisher z for {len(subs)} subjects, atlas {args.atlas} ({len(names)} parcels, {atlas_tsv}).')
    out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(args.workers) as ex:
        rows = list(ex.map(lambda s: one_subject(xcpd, out, s, args.atlas, names), subs))
    pd.DataFrame(rows).to_csv(out / 'subjects_converted.tsv', sep='\t', index=False, float_format='%.6f')
    (out / 'dataset_description.json').write_text(json.dumps({
        'Name': f'Fisher z functional connectivity, atlas {args.atlas}',
        'BIDSVersion': '1.10.0',
        'DatasetType': 'derivative',
        'GeneratedBy': [{'Name': 'make_fisherz.py', 'Version': code_version(args.code_version),
                         'Description': 'scripts/post/make_fisherz.py subjects; numpy, pandas, scipy'}],
        'SourceDatasets': [{'URL': 'bids:xcp_d'}],
        'DatasetLinks': {'xcp_d': Path(os.path.relpath(xcpd.resolve(), out.resolve())).as_posix()},
    }, indent=2) + '\n')
    print(f'Wrote {len(rows)} matrices under {out}, listed in subjects_converted.tsv.')


def run_group(args):
    out = args.out
    atlas_tsv = find_atlas_tsv(args.atlas, args.atlas_tsv, [args.xcpd_dir / 'sourcedata' / 'atlases', Path('output/atlas')])
    atlas = pd.read_csv(atlas_tsv, sep='\t')
    names = atlas['name'].tolist()
    conv = pd.read_csv(out / 'subjects_converted.tsv', sep='\t')
    excluded = set()
    if args.exclusions and args.exclusions.exists():
        excl = pd.read_csv(args.exclusions, sep='\t', dtype=str)
        excluded = set(excl.loc[excl['stage'] != 'coverage', 'subject_id'])
        print(f'{len(excluded)} subjects excluded before the node set ({args.exclusions}; "coverage" rows ignored).')
    else:
        print('No exclusions file: every converted subject is in the pool.')
    pool = [s for s in conv['subject'] if s not in excluded]
    cov = pd.read_csv(args.coverage, sep='\t', index_col=0)
    missing_cov = sorted(set(pool) - set(cov.index))
    if missing_cov:
        sys.exit(f'No coverage row for {len(missing_cov)} subjects, e.g. {missing_cov[:5]}. Rerun xcpd_group_qc.py.')
    cov = cov.loc[pool, names]
    valid = cov >= args.min_coverage
    pct = 100 * valid.mean(axis=0)
    keep = (pct >= args.min_pct).to_numpy()
    missing = (~valid.loc[:, keep]).sum(axis=1)
    subs = [s for s in pool if missing[s] == 0]
    dropped = missing[missing > 0]
    n = int(keep.sum())
    print(f'Node set {args.name}: {n} of {len(names)} parcels, {len(subs)} of {len(pool)} subjects.')

    gdir = out / 'group' / args.name
    gdir.mkdir(parents=True, exist_ok=True)
    conv = conv.set_index('subject')
    z = np.empty((len(subs), n, n), dtype=np.float32)
    r = np.empty_like(z)
    for i, s in enumerate(subs):
        m = pd.read_csv(out / conv.loc[s, 'file'], sep='\t', index_col=0, na_values='n/a').to_numpy()[np.ix_(keep, keep)]
        assert not np.isnan(m).any(), f'{s}: NaN inside the node set (coverage table and matrix disagree)'
        z[i] = m
        r[i] = np.tanh(m)
        np.fill_diagonal(r[i], 1.0)
    np.save(gdir / f'group_fisherz_{args.name}.npy', z)
    np.save(gdir / f'group_r_{args.name}.npy', r)
    # MATLAB and the Brain Connectivity Toolbox expect nodes x nodes x subjects.
    savemat(gdir / f'group_fisherz_{args.name}.mat',
            {'fisherz': np.moveaxis(z, 0, -1), 'r': np.moveaxis(r, 0, -1),
             'node_names': np.array(atlas.loc[keep, 'name'].tolist(), dtype=object),
             'subjects': np.array(subs, dtype=object)}, do_compression=True)

    nodes = atlas.loc[keep].copy()
    nodes.insert(0, 'order', range(1, n + 1))
    nodes['pct_subjects_valid'] = pct[keep].round(2).to_numpy()
    nodes.to_csv(gdir / 'nodes.tsv', sep='\t', index=False)
    atlas.loc[~keep, [c for c in atlas.columns if c not in ('x_mm', 'y_mm', 'z_mm')]].assign(
        pct_subjects_valid=pct[~keep].round(2).to_numpy()).to_csv(gdir / 'nodes_dropped.tsv', sep='\t', index=False)

    st = pd.DataFrame({'order': range(1, len(subs) + 1), 'subject': subs})
    if args.subject_info and args.subject_info.exists():
        info = pd.read_csv(args.subject_info, sep='\t').set_index('subject')
        cols = [c for c in args.subject_cols if c in info.columns]
        st = st.join(info[cols], on='subject')
    st.to_csv(gdir / 'subjects.tsv', sep='\t', index=False, float_format='%.4f')

    kept_names = np.array(names)[keep]
    lists = {s: [nm for nm, ok in zip(kept_names, valid.loc[s].to_numpy()[keep]) if not ok] for s in dropped.index}
    pd.DataFrame({'subject': dropped.index, 'n_missing_nodes': dropped.to_numpy(),
                  'missing_nodes': [','.join(lists[s]) for s in dropped.index]}
                 ).to_csv(gdir / 'subjects_dropped_coverage.tsv', sep='\t', index=False)
    today = datetime.date.today().isoformat()
    pd.DataFrame([{'subject_id': s, 'session': '', 'stage': 'coverage',
                   'reason': f'parcel coverage under {args.min_coverage:g} in {len(lists[s])} of the {n} parcels '
                             f'kept by node set {args.name}: {", ".join(lists[s])}',
                   'metric': 'n_missing_nodes', 'value': len(lists[s]), 'threshold': 0, 'date': today,
                   'decided_by': ''} for s in dropped.index], columns=EXCLUSION_COLS
                 ).to_csv(gdir / 'exclusions_to_append.tsv', sep='\t', index=False)
    (gdir / 'README.md').write_text(
        f'# Node set {args.name}\n\n'
        f'Made by `scripts/post/make_fisherz.py group` (code {code_version(args.code_version)}) on {today}.\n\n'
        f'- Parcels kept: valid (coverage >= {args.min_coverage:g}) in at least {args.min_pct:g} percent of the '
        f'{len(pool)} subjects in the pool: {n} of {len(names)}.\n'
        f'- Subjects: the {len(subs)} with every kept parcel valid; {len(dropped)} left out '
        '(`subjects_dropped_coverage.tsv`; rows for the exclusions file in `exclusions_to_append.tsv`).\n'
        f'- `group_fisherz_{args.name}.npy`, `group_r_{args.name}.npy`: subjects x nodes x nodes, float32, in '
        'the order of `subjects.tsv` and `nodes.tsv`. Fisher z diagonal 0, r diagonal 1.\n'
        f'- `group_fisherz_{args.name}.mat`: `fisherz` and `r` as nodes x nodes x subjects, plus `node_names` '
        'and `subjects`.\n'
        '- Not thresholded and not harmonized.\n')
    print(f'Wrote stacks of shape {z.shape} to {gdir}. {len(dropped)} subjects left out for coverage; '
          f'their rows for the exclusions file are in exclusions_to_append.tsv.')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('step', choices=['subjects', 'group'])
    ap.add_argument('--atlas', default='MSB', help='atlas name, as given to XCP-D --atlases')
    ap.add_argument('--atlas-tsv', default=None, help='atlas label table (default: found under the XCP-D '
                    'output or output/atlas)')
    ap.add_argument('--xcpd-dir', type=Path, default=Path('output/xcp_d'))
    ap.add_argument('--out', type=Path, default=Path('output/connectivity'))
    ap.add_argument('--code-version', default=None, help='git commit of this code, if git cannot tell')
    g1 = ap.add_argument_group('subjects step')
    g1.add_argument('--subjects', type=Path, default=None, help='subject list (default: XCP-D QC table, then '
                    'every sub-* folder)')
    g1.add_argument('--xcpd-qc', type=Path, default=Path('output/qc/xcpd_group/xcpd_group_qc.tsv'),
                    help='use the subjects marked xcpd_ok in this table')
    g1.add_argument('--workers', type=int, default=8)
    g2 = ap.add_argument_group('group step')
    g2.add_argument('--coverage', type=Path, default=Path('output/qc/xcpd_group/parcel_coverage.tsv'))
    g2.add_argument('--min-coverage', type=float, default=0.5, help='the --min-coverage XCP-D ran with')
    g2.add_argument('--min-pct', type=float, default=99.0, help='keep parcels valid in at least this percent')
    g2.add_argument('--exclusions', type=Path, default=Path('cohort/exclusions.tsv'))
    g2.add_argument('--subject-info', type=Path, default=Path('output/qc/xcpd_group/xcpd_group_qc.tsv'),
                    help='table with a subject column; --subject-cols are copied into subjects.tsv')
    g2.add_argument('--subject-cols', nargs='+', default=SUBJECT_COLS)
    g2.add_argument('--name', default=None, help='node set name (default cov<coverage>-pct<min-pct>)')
    args = ap.parse_args()
    if args.step == 'subjects':
        run_subjects(args)
    else:
        args.name = args.name or f'cov{round(100 * args.min_coverage)}-pct{args.min_pct:g}'
        run_group(args)


if __name__ == '__main__':
    main()
