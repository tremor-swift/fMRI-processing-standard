"""End-to-end tests of the Python steps on small synthetic data (no imaging data needed).

Run from the repository root:
  python -m unittest discover -s tests -v
"""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy.io import loadmat

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / 'scripts'


def run(script: str, *args, cwd=None):
    res = subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)], cwd=cwd,
                         capture_output=True, text=True)
    if res.returncode != 0:
        raise AssertionError(f'{script} failed:\n{res.stdout}\n{res.stderr}')
    return res.stdout


def make_atlas(tmp: Path):
    """Six parcels on a 2 mm grid centred on x = 0: three left, three right."""
    data = np.zeros((20, 10, 10), dtype=np.int16)
    for k, (x0, x1) in enumerate([(1, 4), (4, 7), (7, 10)]):
        data[x0:x1, 2:8, 2:8] = k + 1          # x < 0: left
        data[19 - x1 + 1:19 - x0 + 1, 2:8, 2:8] = k + 4   # x > 0: right
    affine = np.diag([2.0, 2.0, 2.0, 1.0])
    affine[:3, 3] = [-19.0, -10.0, -10.0]
    nib.save(nib.Nifti1Image(data, affine), str(tmp / 'atlas.nii.gz'))
    names = ['A-lh', 'B_L', 'Net_R_C', 'A-rh', 'B_R', 'Net_L_C']  # 3 and 6 have the wrong side
    pd.DataFrame({'Index': range(1, 7), 'Name': names, 'network_label': ['X', 'Y', 'Z', 'X', 'Y', 'Z']}).to_csv(
        tmp / 'labels.csv', index=False)
    return names


class TestAtlas(unittest.TestCase):
    def test_package_and_fix_names(self):
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            make_atlas(tmp)
            run('atlas/make_bids_atlas.py', '--image', tmp / 'atlas.nii.gz', '--labels', tmp / 'labels.csv',
                '--name', 'Toy', '--res', '2', '--out', tmp / 'atlas', '--fix-hemisphere-names')
            stem = tmp / 'atlas' / 'tpl-MNI152NLin6Asym' / 'tpl-MNI152NLin6Asym_atlas-Toy_res-2_dseg'
            tsv = pd.read_csv(f'{stem}.tsv', sep='\t')
            self.assertEqual(list(tsv['name']), ['A-lh', 'B_L', 'Net_L_C', 'A-rh', 'B_R', 'Net_R_C'])
            self.assertEqual(list(tsv['hemisphere']), ['L', 'L', 'L', 'R', 'R', 'R'])
            self.assertEqual(int(tsv['name_changed'].sum()), 2)
            self.assertIn('network_label', tsv.columns)
            self.assertTrue((tmp / 'atlas' / 'atlas-Toy_description.json').exists())
            dd = json.loads((tmp / 'atlas' / 'dataset_description.json').read_text())
            self.assertEqual(dd['DatasetType'], 'derivative')
            src = np.asanyarray(nib.load(str(tmp / 'atlas.nii.gz')).dataobj)
            out = nib.load(f'{stem}.nii.gz')
            self.assertTrue(np.array_equal(np.asanyarray(out.dataobj), src))
            self.assertEqual(int(out.header['qform_code']), int(out.header['sform_code']))

    def test_label_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as t:
            tmp = Path(t)
            make_atlas(tmp)
            (tmp / 'labels.txt').write_text('1 A\n2 B\n3 C\n')
            res = subprocess.run([sys.executable, str(SCRIPTS / 'atlas/make_bids_atlas.py'), '--image',
                                  str(tmp / 'atlas.nii.gz'), '--labels', str(tmp / 'labels.txt'), '--name', 'Toy',
                                  '--out', str(tmp / 'atlas')], capture_output=True, text=True)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn('not in the table', res.stderr)


def fake_xcpd(root: Path, names: list, n_sub: int, rng, missing: dict):
    """XCP-D-like outputs: LINC QC, coverage, and Pearson matrices, one run per subject."""
    xcpd = root / 'output' / 'xcp_d'
    subs = [f'sub-{i:02d}' for i in range(1, n_sub + 1)]
    n = len(names)
    for s in subs:
        func = xcpd / s / 'ses-1' / 'func'
        func.mkdir(parents=True)
        pre = f'{s}_ses-1_task-rest_space-MNI152NLin6Asym'
        ts = rng.standard_normal((200, n))
        ts[:, 1] += ts[:, 0]
        r = np.corrcoef(ts.T)
        cov = np.full(n, 0.9)
        for j in missing.get(s, []):
            r[j, :] = r[:, j] = np.nan
            cov[j] = 0.2
        pd.DataFrame(r, index=names, columns=names).rename_axis('Node').to_csv(
            func / f'{pre}_atlas-Toy_stat-pearsoncorrelation_relmat.tsv', sep='\t', na_rep='n/a')
        (func / f'{pre}_atlas-Toy_stat-pearsoncorrelation_relmat.json').write_text('{}')
        pd.DataFrame({'Node': names, 'coverage': cov}).to_csv(
            func / f'{pre}_atlas-Toy_stat-coverage_bold.tsv', sep='\t', index=False)
        pd.DataFrame([{'mean_fd': rng.uniform(.05, .3), 'num_retained_volumes': 190, 'coreg_dice': rng.uniform(.85, .95),
                       'norm_dice': rng.uniform(.85, .95)}]).to_csv(func / f'{pre}_desc-linc_qc.tsv', sep='\t', index=False)
    return xcpd, subs


class TestConnectivity(unittest.TestCase):
    def test_qc_fisherz_group_and_group_qc(self):
        rng = np.random.default_rng(0)
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            make_atlas(root)
            run('atlas/make_bids_atlas.py', '--image', root / 'atlas.nii.gz', '--labels', root / 'labels.csv',
                '--name', 'Toy', '--out', root / 'output' / 'atlas', '--fix-hemisphere-names')
            names = pd.read_csv(next((root / 'output/atlas').glob('tpl-*/*_dseg.tsv')), sep='\t')['name'].tolist()
            # 30 subjects, sub-30 excluded for motion: pool of 29. Parcel 5 is missing in 3 of them (26/29 valid,
            # 89.7 percent) and parcel 2 in one (28/29, 96.6 percent).
            missing = {'sub-03': [5], 'sub-07': [5], 'sub-11': [5], 'sub-20': [2]}
            xcpd, subs = fake_xcpd(root, names, 30, rng, missing)
            cohort = root / 'cohort'
            cohort.mkdir()
            pd.DataFrame([{'subject_id': 'sub-30', 'session': '', 'stage': 'group_qc', 'reason': 'mean FD',
                           'metric': 'mean_fd', 'value': 0.6, 'threshold': 0.55, 'date': '', 'decided_by': ''}]
                         ).to_csv(cohort / 'exclusions.tsv', sep='\t', index=False)

            run('qc/xcpd_group_qc.py', '--atlas', 'Toy', '--fmriprep-qc', 'none.tsv', '--status', 'none.tsv', cwd=root)
            qc = pd.read_csv(root / 'output/qc/xcpd_group/xcpd_group_qc.tsv', sep='\t')
            self.assertEqual(int(qc['xcpd_ok'].sum()), 30)
            rule = pd.read_csv(root / 'output/qc/xcpd_group/nodeset_rule.tsv', sep='\t').set_index('min_pct_subjects')
            self.assertEqual(rule.loc[99, 'n_subjects_in_pool'], 29)
            self.assertEqual(rule.loc[99, 'n_parcels_kept'], 4)
            self.assertEqual(rule.loc[90, 'n_parcels_kept'], 5)
            self.assertEqual(rule.loc[95, 'n_subjects_left'], 28)

            run('post/make_fisherz.py', 'subjects', '--atlas', 'Toy', cwd=root)
            f = next((root / 'output/connectivity/sub-01/ses-1/func').glob('*stat-fisherz_relmat.tsv'))
            z = pd.read_csv(f, sep='\t', index_col=0).to_numpy()
            r = pd.read_csv(next((xcpd / 'sub-01/ses-1/func').glob('*relmat.tsv')), sep='\t', index_col=0).to_numpy()
            off = ~np.eye(len(r), dtype=bool)
            self.assertTrue(np.allclose(z[off], np.arctanh(r[off]), atol=1e-6))
            self.assertTrue(np.all(np.diag(z) == 0))
            z3 = pd.read_csv(next((root / 'output/connectivity/sub-03/ses-1/func').glob('*fisherz*.tsv')), sep='\t',
                             index_col=0, na_values='n/a').to_numpy()
            self.assertTrue(np.isnan(z3[5]).all())

            run('post/make_fisherz.py', 'group', '--atlas', 'Toy', '--min-pct', '96', cwd=root)
            g = root / 'output/connectivity/group/cov50-pct96'
            stack = np.load(g / 'group_fisherz_cov50-pct96.npy')
            # At 96 percent parcel 5 is dropped and parcel 2 kept, so sub-20 is left out for coverage.
            self.assertEqual(stack.shape, (28, 5, 5))
            nodes = pd.read_csv(g / 'nodes.tsv', sep='\t')
            self.assertNotIn(names[5], nodes['name'].tolist())
            subj = pd.read_csv(g / 'subjects.tsv', sep='\t')
            self.assertNotIn('sub-20', subj['subject'].tolist())
            self.assertNotIn('sub-30', subj['subject'].tolist())
            app = pd.read_csv(g / 'exclusions_to_append.tsv', sep='\t')
            self.assertEqual(app['subject_id'].tolist(), ['sub-20'])
            self.assertEqual(app['stage'].tolist(), ['coverage'])
            mat = loadmat(g / 'group_fisherz_cov50-pct96.mat')
            self.assertEqual(mat['fisherz'].shape, (5, 5, 28))
            self.assertTrue(np.allclose(mat['fisherz'][:, :, 0], stack[0]))
            rstack = np.load(g / 'group_r_cov50-pct96.npy')
            self.assertTrue(np.allclose(np.diagonal(rstack, axis1=1, axis2=2), 1))

            # Group QC on top: fMRIPrep-style motion table, covariates, and the appended exclusions
            motion = pd.DataFrame({'subject': subs, 'fmriprep_done': True, 'mean_fd': rng.uniform(.05, .3, 30),
                                   'pct_censored': rng.uniform(0, 5, 30), 'retained_s': rng.uniform(400, 600, 30),
                                   'manufacturer': rng.choice(['A', 'B'], 30)})
            motion.to_csv(root / 'motion.tsv', sep='\t', index=False)
            pd.DataFrame({'subject': [s.removeprefix('sub-') for s in subs], 'age': rng.uniform(40, 80, 30),
                          'sex': rng.choice(['F', 'M'], 30), 'site': rng.choice([1, 2, 3], 30)}
                         ).to_csv(cohort / 'covariates.tsv', sep='\t', index=False)
            excl = pd.concat([pd.read_csv(cohort / 'exclusions.tsv', sep='\t'), app])
            excl.to_csv(cohort / 'exclusions.tsv', sep='\t', index=False)
            run('qc/group_connectivity_qc.py', '--group-dir', g, '--motion', 'motion.tsv',
                '--covariates', 'cohort/covariates.tsv', '--categorical', 'site',
                '--qcfc-model', 'age_sex=age,sex', '--qcfc-model', 'full=age,sex,site',
                '--group-by', 'manufacturer,site', '--motion-vs', 'age,sex,site', '--compare', 'age,sex,site',
                '--n-perm', '200', '--min-group', '1', cwd=root)
            out = root / 'output/qc/group_connectivity'
            qs = pd.read_csv(out / 'qcfc_summary.tsv', sep='\t')
            self.assertEqual(qs['model'].tolist(), ['age_sex', 'full'])
            self.assertEqual(int(qs['n_edges'].iloc[0]), 10)
            self.assertEqual(int(qs['n_subjects'].iloc[0]), 28)
            self.assertIn('distance_spearman_rho', qs.columns)
            eb = pd.read_csv(out / 'exclusion_bias.tsv', sep='\t')
            self.assertTrue({'coverage_vs_included', 'all_excluded_vs_included'} <= set(eb['comparison']))
            self.assertTrue((out / 'coverage_drops_by_manufacturer.tsv').exists())


class TestFmriprepQC(unittest.TestCase):
    def test_motion_and_censoring(self):
        rng = np.random.default_rng(1)
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            func = root / 'fmriprep/sub-01/func'
            func.mkdir(parents=True)
            n = 240
            motion = np.cumsum(rng.normal(0, 0.02, (n, 6)), axis=0)
            motion[:, 3:] /= 50
            motion[100, 0] += 3.0   # one jerk: two frames over 0.5 mm
            d = np.abs(np.diff(motion, axis=0))
            d[:, 3:] *= 50
            fd = np.concatenate([[np.nan], d.sum(axis=1)])
            conf = pd.DataFrame(motion, columns=['trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z'])
            conf['framewise_displacement'] = fd
            conf['std_dvars'] = 1.0
            conf['non_steady_state_outlier00'] = 0
            conf.to_csv(func / 'sub-01_task-rest_desc-confounds_timeseries.tsv', sep='\t', index=False, na_rep='n/a')
            (func / 'sub-01_task-rest_space-MNI152NLin6Asym_res-2_desc-preproc_bold.json').write_text(
                json.dumps({'RepetitionTime': 2.5}))
            bids = root / 'bids/sub-01/func'
            bids.mkdir(parents=True)
            (bids / 'sub-01_task-rest_bold.json').write_text(json.dumps({'Manufacturer': 'Acme', 'RepetitionTime': 2.5}))
            run('qc/fmriprep_group_qc.py', '--fmriprep-dir', root / 'fmriprep', '--bids-dir', root / 'bids',
                '--out', root / 'qc')
            q = pd.read_csv(root / 'qc/fmriprep_group_qc.tsv', sep='\t').iloc[0]
            after = np.nan_to_num(fd)[1:]
            self.assertAlmostEqual(q['mean_fd'], after.mean(), places=3)
            self.assertEqual(q['n_nonsteady'], 1)
            self.assertEqual(q['n_censored'], int((after > 0.5).sum()))
            self.assertAlmostEqual(q['retained_s'], (len(after) - (after > 0.5).sum()) * 2.5, places=3)
            self.assertEqual(q['manufacturer'], 'Acme')
            self.assertIn('mean_fd_lp', q.index)


if __name__ == '__main__':
    unittest.main()
