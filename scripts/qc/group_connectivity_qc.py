"""Group QC of the final connectivity matrices, and a check of who was left out.

Parts (each writes its own tables to --out):
  motion     Mean FD, percent censored, and clean time by each --group-by column, for everyone with
             fMRIPrep motion data and for the final sample, with Kruskal-Wallis tests. With
             --stratify, the tests are also run within each level of that column: FD is measured
             per frame, so values at different TRs are not on one scale.
  coverage   Where the node-set (coverage) exclusions come from, by each --group-by column.
  qcfc       QC-FC (Power 2012; Parkes 2018): across subjects, the partial correlation between each
             edge's Fisher z and mean FD, adjusting for the covariates of each --qcfc-model. Reports
             the share of edges with p < 0.05 and FDR q < 0.05, the median |QC-FC|, and the Spearman
             correlation of QC-FC with the distance between parcel centroids (distance dependence).
  motion_vs  Does mean FD track the --motion-vs variables (age, clinical severity, ...)? Spearman,
             Mann-Whitney, or Kruskal-Wallis, in both samples.
  bias       Do the excluded subjects differ from the included ones on the --compare variables?
             Each exclusion stage against the included subjects, and all exclusions together:
             Mann-Whitney, Fisher exact, or a permutation chi-square (valid with small cells, such as
             many small sites). Holm-corrected within each comparison.

Variable types: a column listed in --categorical is categorical. Otherwise, a column with two values
is binary (the test reports the second value in sorted order as "yes"), a numeric column with more
values is continuous, and a text column with more values is categorical.

Inputs: the node-set folder from make_fisherz.py group; the fMRIPrep group QC table (motion for
everyone, including subjects XCP-D did not process); optionally a covariate table with a subject
column, and the exclusions file (stage column: input, xcpd, group_qc, coverage, ...).

Usage, from the repository root (an example; every variable name is yours):
  python scripts/qc/group_connectivity_qc.py --group-dir output/connectivity/group/cov50-pct99 \
      --covariates cohort/covariates.tsv --categorical site,protocol \
      --qcfc-model age_sex=age,sex --qcfc-model full=age,sex,protocol,site \
      --group-by protocol,manufacturer,site --stratify protocol \
      --motion-vs age,sex,updrs3 --compare age,sex,updrs3,manufacturer,site
"""
import argparse
import json
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MOTION_COLS = ['mean_fd', 'pct_censored', 'retained_s']


def code_version(given: str = None) -> str:
    if given:
        return given
    try:
        return subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=Path(__file__).resolve().parent,
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return 'unknown'


def norm_id(s) -> str:
    s = str(s).strip()
    return s if s.startswith('sub-') else f'sub-{s}'


def split(x: str) -> list:
    return [v.strip() for v in x.split(',') if v.strip()] if x else []


def present(cols: list, d: pd.DataFrame, what: str) -> list:
    """The columns of cols that d has, with a warning for each missing one."""
    missing = [c for c in cols if c not in d.columns]
    for c in missing:
        warnings.warn(f'{what} column {c} not found; skipped')
    return [c for c in cols if c in d.columns]


def levels(s: pd.Series) -> list:
    vals = list(s.dropna().unique())
    try:
        return sorted(vals)
    except TypeError:
        return sorted(vals, key=str)


def kind(s: pd.Series, name: str, categorical: set) -> str:
    if name in categorical:
        return 'categorical'
    n = s.dropna().nunique()
    if n < 2:
        return 'constant'
    if n == 2:
        return 'binary'
    return 'continuous' if pd.api.types.is_numeric_dtype(s) else 'categorical'


# --- loading ------------------------------------------------------------------------------------
def load(a) -> tuple:
    final = pd.read_csv(a.group_dir / 'subjects.tsv', sep='\t')['subject'].map(norm_id).tolist()
    motion = pd.read_csv(a.motion, sep='\t')
    motion['subject'] = motion['subject'].map(norm_id)
    if 'fmriprep_done' in motion.columns:
        motion = motion[motion['fmriprep_done'].astype(bool)]
    d = motion.set_index('subject')
    if a.covariates:
        sep = ',' if a.covariates.suffix.lower() == '.csv' else '\t'
        cov = pd.read_csv(a.covariates, sep=sep, dtype={a.id_col: str})  # keep leading zeros in IDs
        cov['subject'] = cov.pop(a.id_col).map(norm_id)
        cov = cov.set_index('subject')
        cov = cov.drop(columns=[c for c in MOTION_COLS if c in cov.columns])  # motion always from the QC table
        d = d.drop(columns=[c for c in cov.columns if c in d.columns]).join(cov, how='outer')
    if a.xcpd_qc and a.xcpd_qc.exists():
        x = pd.read_csv(a.xcpd_qc, sep='\t')
        x['subject'] = x['subject'].map(norm_id)
        if 'n_parcels_below_cov' in x.columns:
            d = d.join(x.set_index('subject')[['n_parcels_below_cov']], how='left')

    absent = [s for s in final if s not in d.index]
    if absent:
        warnings.warn(f'{len(absent)} final subjects have no motion row, e.g. {absent[:5]}')
        d = d.reindex(d.index.union(absent))
    d['group'] = pd.Series(np.nan, index=d.index, dtype=object)
    d.loc[d.index.isin(final), 'group'] = 'included'
    if a.exclusions and a.exclusions.exists():
        excl = pd.read_csv(a.exclusions, sep='\t', dtype=str)
        excl['subject_id'] = excl['subject_id'].map(norm_id)
        clash = sorted(set(excl['subject_id']) & set(final))
        if clash:
            warnings.warn(f'{len(clash)} subjects are in the exclusions file and in the final sample: {clash[:5]}')
        for sid, stage in zip(excl['subject_id'], excl['stage']):
            if sid not in d.index:
                d.loc[sid, 'group'] = stage
            elif pd.isna(d.at[sid, 'group']):
                d.at[sid, 'group'] = stage
    loose = d.index[d['group'].isna()].tolist()
    if loose:
        warnings.warn(f'{len(loose)} subjects are neither in the final sample nor in the exclusions file '
                      f'(e.g. {loose[:5]}); they are labelled "unaccounted". Did you append exclusions_to_append.tsv?')
        d.loc[loose, 'group'] = 'unaccounted'
    return d, final


def samples(d: pd.DataFrame) -> dict:
    allm = d[d['mean_fd'].notna()]
    fin = d[d['group'] == 'included']
    return {f'all_with_motion_{len(allm)}': allm, f'final_{len(fin)}': fin}


def quartiles(x: pd.Series) -> dict:
    x = x.dropna()
    return {'n': len(x), 'median': x.median(), 'q1': x.quantile(.25), 'q3': x.quantile(.75), 'max': x.max()}


# --- parts --------------------------------------------------------------------------------------
def motion_tables(d, a, out):
    rows, tests = [], []
    metrics = [m for m in MOTION_COLS if m in d.columns]
    for by in a.group_by:
        if by not in d.columns:
            warnings.warn(f'--group-by column {by} not found; skipped')
            continue
        for sname, s in samples(d).items():
            for level, g in s.groupby(by):
                row = {'grouping': by, 'level': level, 'sample': sname, 'n': len(g)}
                for m in metrics:
                    q = quartiles(g[m])
                    row.update({f'{m}_{k}': q[k] for k in ['median', 'q1', 'q3', 'max']})
                rows.append(row)
            strata = [('all', s)]
            if a.stratify and a.stratify != by and a.stratify in s.columns:
                strata += [(f'{a.stratify}={lvl}', g) for lvl, g in s.groupby(a.stratify)]
            for within, sub in strata:
                for m in ['mean_fd', 'pct_censored']:
                    if m not in sub.columns:
                        continue
                    groups = [g[m].dropna().to_numpy() for _, g in sub.groupby(by)]
                    groups = [g for g in groups if len(g)]
                    if len(groups) < 2:
                        continue
                    h, p = stats.kruskal(*groups)
                    tests.append({'grouping': by, 'sample': sname, 'within': within, 'measure': m,
                                  'test': 'Kruskal-Wallis', 'n_groups': len(groups),
                                  'n': int(sum(len(g) for g in groups)), 'H': h, 'p': p})
    pd.DataFrame(rows).to_csv(out / 'motion_by_group.tsv', sep='\t', index=False, float_format='%.4f')
    tests = pd.DataFrame(tests)
    tests.to_csv(out / 'motion_tests.tsv', sep='\t', index=False, float_format='%.4g')
    return tests


def coverage_drops(d, a, out):
    pool = d[d['group'].isin(['included', 'coverage'])]
    if not (pool['group'] == 'coverage').any():
        return None
    res = {}
    for by in [c for c in a.group_by if c in d.columns]:
        agg = dict(n_pool=('group', 'size'), n_coverage_dropped=('group', lambda x: int((x == 'coverage').sum())),
                   n_included=('group', lambda x: int((x == 'included').sum())))
        if 'n_parcels_below_cov' in pool.columns:
            agg['median_parcels_below_cov'] = ('n_parcels_below_cov', 'median')
        t = pool.groupby(by).agg(**agg).reset_index()
        t.insert(t.columns.get_loc('n_coverage_dropped') + 1, 'pct_dropped',
                 (100 * t['n_coverage_dropped'] / t['n_pool']).round(1))
        t.to_csv(out / f'coverage_drops_by_{by}.tsv', sep='\t', index=False)
        res[by] = t
    return res


def design(d, m, cols, categorical):
    X = [np.ones((len(m), 1))]
    for c in cols:
        k = kind(d[c], c, categorical)
        if k == 'categorical':
            X.append(pd.get_dummies(m[c].astype(str), drop_first=True, dtype=float).to_numpy())
        elif k == 'binary':
            X.append((m[c] == levels(d[c])[1]).astype(float).to_numpy()[:, None])
        elif k == 'continuous':
            X.append(m[c].astype(float).to_numpy()[:, None])
    return np.column_stack(X)


def partial_r(y: np.ndarray, X: np.ndarray, Y: np.ndarray):
    """Correlation of y with each column of Y after regressing X (with intercept) out of both."""
    ey = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    E = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
    r = (ey @ E) / (np.linalg.norm(ey) * np.linalg.norm(E, axis=0))
    df = len(y) - np.linalg.matrix_rank(X) - 1
    t = r * np.sqrt(df / (1 - r ** 2))
    return r, 2 * stats.t.sf(np.abs(t), df), df


def qcfc(d, a, out):
    z = np.load(next(a.group_dir.glob('group_fisherz_*.npy')))
    nodes = pd.read_csv(a.group_dir / 'nodes.tsv', sep='\t')
    subs = pd.read_csv(a.group_dir / 'subjects.tsv', sep='\t')['subject'].map(norm_id)
    iu = np.triu_indices(len(nodes), 1)
    table = pd.DataFrame({'node_i': nodes['name'].to_numpy()[iu[0]], 'node_j': nodes['name'].to_numpy()[iu[1]]})
    dist = None
    if {'x_mm', 'y_mm', 'z_mm'} <= set(nodes.columns):
        xyz = nodes[['x_mm', 'y_mm', 'z_mm']].to_numpy()
        dist = np.linalg.norm(xyz[iu[0]] - xyz[iu[1]], axis=1)
        table['distance_mm'] = dist
    s = d.loc[subs]
    edges = z[:, iu[0], iu[1]].astype(float)
    models = a.qcfc_model or {'unadjusted': []}
    summary = []
    for name, cols in models.items():
        cols = present(cols, d, f'QC-FC model {name}:')
        ok = s[['mean_fd', *cols]].notna().all(axis=1).to_numpy()
        m = s[ok]
        r, p, df = partial_r(m['mean_fd'].to_numpy(dtype=float), design(d, m, cols, a.categorical), edges[ok])
        q = stats.false_discovery_control(p)
        table[f'qcfc_{name}'], table[f'p_{name}'], table[f'q_{name}'] = r, p, q
        row = {'model': name, 'covariates': ', '.join(cols) or 'none', 'n_subjects': int(ok.sum()), 'df': df,
               'n_edges': len(r), 'pct_edges_p05': 100 * (p < .05).mean(), 'pct_edges_fdr05': 100 * (q < .05).mean(),
               'median_abs_qcfc': np.median(np.abs(r)), 'median_qcfc': np.median(r)}
        if dist is not None:
            rho, rho_p = stats.spearmanr(r, dist)
            row.update({'distance_spearman_rho': rho, 'distance_p': rho_p})
        row['subjects_left_out'] = ', '.join(subs[~ok]) or 'none'
        summary.append(row)
    table.to_csv(out / 'qcfc_edges.tsv', sep='\t', index=False, float_format='%.6g')
    summary = pd.DataFrame(summary)
    summary.to_csv(out / 'qcfc_summary.tsv', sep='\t', index=False, float_format='%.4g')
    return summary


def test_against_fd(d, s, v, cats):
    ok = s[['mean_fd', v]].dropna()
    k = kind(d[v], v, cats)
    if k == 'continuous':
        rho, p = stats.spearmanr(ok['mean_fd'], ok[v].astype(float))
        return {'test': 'Spearman', 'effect': rho, 'effect_type': 'rho', 'p': p, 'n': len(ok)}
    if k == 'binary':
        yes = levels(d[v])[1]
        x, y = ok.loc[ok[v] == yes, 'mean_fd'], ok.loc[ok[v] != yes, 'mean_fd']
        if len(x) == 0 or len(y) == 0:
            return None
        u, p = stats.mannwhitneyu(x, y)
        return {'test': 'Mann-Whitney U', 'effect': 2 * u / (len(x) * len(y)) - 1,
                'effect_type': f'rank-biserial (positive = more motion when {v} = {yes})', 'p': p, 'n': len(ok),
                'median_fd_yes': x.median(), 'median_fd_no': y.median()}
    if k == 'categorical':
        groups = [g['mean_fd'].to_numpy() for _, g in ok.groupby(v)]
        if len(groups) < 2:
            return None
        h, p = stats.kruskal(*groups)
        return {'test': 'Kruskal-Wallis', 'effect': h, 'effect_type': 'H', 'p': p, 'n': len(ok)}
    return None


def motion_vs(d, a, out):
    rows = []
    variables = present(a.motion_vs, d, '--motion-vs')
    for sname, s in samples(d).items():
        for v in variables:
            res = test_against_fd(d, s, v, a.categorical)
            if res:
                rows.append({'sample': sname, 'variable': v, **res})
    res = pd.DataFrame(rows)
    res.to_csv(out / 'motion_vs_variables.tsv', sep='\t', index=False, float_format='%.4g')
    return res


def holm(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    adj = np.minimum(np.maximum.accumulate((len(p) - np.arange(len(p))) * p[order]), 1)
    res = np.empty_like(adj)
    res[order] = adj
    return res


def perm_chi2(codes: np.ndarray, label: np.ndarray, rng, n_perm: int):
    """Chi-square of a categorical variable (integer codes) against a 0/1 label, with a permutation p."""
    k = codes.max() + 1
    tot = np.bincount(codes, minlength=k)
    n1 = label.sum()
    e1, e0 = tot * n1 / len(label), tot * (len(label) - n1) / len(label)

    def chi2(lab):
        o1 = np.bincount(codes[lab == 1], minlength=k)
        return np.sum((o1 - e1) ** 2 / e1) + np.sum(((tot - o1) - e0) ** 2 / e0)

    obs = chi2(label)
    null = np.array([chi2(rng.permutation(label)) for _ in range(n_perm)])
    return obs, (1 + (null >= obs - 1e-9).sum()) / (1 + n_perm), np.sqrt(obs / len(label))


def describe(x: pd.Series, k: str, yes=None) -> str:
    x = x.dropna()
    if not len(x):
        return 'n/a'
    if k == 'continuous':
        q = quartiles(x.astype(float))
        return f'{q["median"]:.3g} [{q["q1"]:.3g}, {q["q3"]:.3g}] (n={q["n"]})'
    if k == 'binary':
        return f'{int((x == yes).sum())}/{len(x)} ({100 * (x == yes).mean():.0f}%)'
    vc = x.value_counts().sort_index()
    return f'{len(vc)} levels (n={len(x)})' if len(vc) > 8 else ', '.join(f'{i} {v}' for i, v in vc.items())


def bias(d, a, out, rng):
    stages = [g for g in d['group'].dropna().unique() if g not in ('included', 'unaccounted')]
    comps = {f'{g}_vs_included': [g] for g in stages if (d['group'] == g).sum() >= a.min_group}
    if len(stages) > 1:
        comps['all_excluded_vs_included'] = stages
    variables = list(dict.fromkeys(a.compare + [m for m in ['mean_fd', 'pct_censored'] if m in d.columns]))
    variables = present(variables, d, '--compare')
    blocks = []
    for label, groups in comps.items():
        s = d[d['group'].isin(groups + ['included'])]
        exc, inc = s[s['group'] != 'included'], s[s['group'] == 'included']
        rows = []
        for v in variables:
            k = kind(d[v], v, a.categorical)
            yes = levels(d[v])[1] if k == 'binary' else None
            row = {'variable': v, 'type': k, 'excluded': describe(exc[v], k, yes), 'included': describe(inc[v], k, yes)}
            xa, xb = exc[v].dropna(), inc[v].dropna()
            if len(xa) == 0 or len(xb) == 0 or k == 'constant':
                rows.append({**row, 'test': 'not tested', 'p': np.nan})
                continue
            if k == 'continuous':
                u, p = stats.mannwhitneyu(xa.astype(float), xb.astype(float))
                row.update({'test': 'Mann-Whitney U', 'effect': 2 * u / (len(xa) * len(xb)) - 1,
                            'effect_type': 'rank-biserial (positive = higher in excluded)', 'p': p})
            elif k == 'binary':
                res = stats.fisher_exact([[(xa == yes).sum(), (xa != yes).sum()], [(xb == yes).sum(), (xb != yes).sum()]])
                row.update({'test': 'Fisher exact', 'effect': res.statistic,
                            'effect_type': f'odds ratio of {v} = {yes}, excluded vs included', 'p': res.pvalue})
            else:
                ok = s[s[v].notna()]
                codes = pd.factorize(ok[v].astype(str), sort=True)[0]
                chi2, p, cv = perm_chi2(codes, (ok['group'] != 'included').to_numpy().astype(int), rng, a.n_perm)
                row.update({'test': f'chi-square, {a.n_perm} permutations', 'effect': cv,
                            'effect_type': "Cramer's V", 'p': p})
            rows.append(row)
        block = pd.DataFrame(rows)
        block.insert(0, 'comparison', label)
        block.insert(1, 'n_excluded', len(exc))
        block.insert(2, 'n_included', len(inc))
        tested = block['p'].notna()
        block.loc[tested, 'p_holm'] = holm(block.loc[tested, 'p'])
        blocks.append(block)
    res = pd.concat(blocks, ignore_index=True) if blocks else pd.DataFrame()
    res.to_csv(out / 'exclusion_bias.tsv', sep='\t', index=False, float_format='%.4g')

    desc = []
    for grp in ['included', *stages, 'unaccounted']:
        g = d[d['group'] == grp]
        if not len(g):
            continue
        row = {'group': grp, 'n': len(g)}
        for v in variables:
            k = kind(d[v], v, a.categorical)
            row[v] = describe(g[v], k, levels(d[v])[1] if k == 'binary' else None)
        desc.append(row)
    pd.DataFrame(desc).to_csv(out / 'exclusion_groups.tsv', sep='\t', index=False)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--group-dir', type=Path, required=True, help='node-set folder from make_fisherz.py group')
    ap.add_argument('--motion', type=Path, default=Path('output/qc/fmriprep_group/fmriprep_group_qc.tsv'))
    ap.add_argument('--xcpd-qc', type=Path, default=Path('output/qc/xcpd_group/xcpd_group_qc.tsv'))
    ap.add_argument('--covariates', type=Path, default=None, help='TSV or CSV with one row per subject')
    ap.add_argument('--id-col', default='subject', help='subject column of the covariate table')
    ap.add_argument('--exclusions', type=Path, default=Path('cohort/exclusions.tsv'))
    ap.add_argument('--categorical', default='', help='comma-separated columns to treat as categorical')
    ap.add_argument('--qcfc-model', action='append', default=[], metavar='NAME=COL,COL',
                    help='a QC-FC model and its covariates; repeat for several (default: no covariates)')
    ap.add_argument('--group-by', default='manufacturer', help='comma-separated columns for the motion tables')
    ap.add_argument('--stratify', default='', help='also test within each level of this column (e.g. protocol)')
    ap.add_argument('--motion-vs', default='', help='comma-separated variables to test against mean FD')
    ap.add_argument('--compare', default='', help='comma-separated variables for the exclusion bias check')
    ap.add_argument('--min-group', type=int, default=3, help='smallest exclusion stage tested on its own')
    ap.add_argument('--n-perm', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=20261111)
    ap.add_argument('--out', type=Path, default=Path('output/qc/group_connectivity'))
    ap.add_argument('--code-version', default=None)
    a = ap.parse_args()
    a.categorical = set(split(a.categorical))
    a.group_by, a.motion_vs, a.compare = split(a.group_by), split(a.motion_vs), split(a.compare)
    a.qcfc_model = {m.split('=', 1)[0]: split(m.split('=', 1)[1]) if '=' in m else [] for m in a.qcfc_model}
    a.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    d, final = load(a)
    print(f'{len(d)} subjects: ' + ', '.join(f'{k} {v}' for k, v in d['group'].value_counts().items()))
    mt = motion_tables(d, a, a.out)
    cd = coverage_drops(d, a, a.out)
    qs = qcfc(d, a, a.out)
    mv = motion_vs(d, a, a.out)
    eb = bias(d, a, a.out, rng)

    (a.out / 'dataset_description.json').write_text(json.dumps({
        'Name': 'Group QC of the connectivity matrices and exclusion bias',
        'BIDSVersion': '1.10.0',
        'DatasetType': 'derivative',
        'GeneratedBy': [{'Name': 'group_connectivity_qc.py', 'Version': code_version(a.code_version),
                         'Description': f'node set {a.group_dir.name}; seed {a.seed}, {a.n_perm} permutations; '
                                        f'QC-FC models {a.qcfc_model or "unadjusted"}'}],
    }, indent=2) + '\n')

    with pd.option_context('display.width', 200, 'display.max_columns', 20, 'display.max_colwidth', 50):
        print('\nQC-FC summary:\n', qs.drop(columns=['subjects_left_out']).to_string(index=False))
        if len(mt):
            print('\nMotion tests:\n', mt.to_string(index=False))
        if cd:
            for by, t in cd.items():
                print(f'\nCoverage drops by {by}:\n', t.to_string(index=False))
        if len(mv):
            print('\nMean FD against variables:\n', mv[['sample', 'variable', 'n', 'test', 'effect', 'p']].to_string(index=False))
        if len(eb):
            print('\nExclusion bias:\n', eb[['comparison', 'variable', 'excluded', 'included', 'p', 'p_holm']].to_string(index=False))
    print(f'\nWrote tables to {a.out}')


if __name__ == '__main__':
    main()
