"""FreeSurfer Euler number for every subject, from recon-all's aseg.stats.

aseg.stats holds the number of surface defect holes per hemisphere before topology fixing. The
Euler number of that surface is 2 - 2 x holes; lower means more defects, which tracks poor T1w
quality (Rosen et al. 2018). Subjects below Q1 - k IQR of the mean Euler number are flagged for a
look at their fMRIPrep segmentation figure. Topology fixing repairs these defects, so a flag is a
reason to look, not to exclude.

Usage, from the repository root:
  python scripts/qc/freesurfer_euler.py [--freesurfer-dir output/fmriprep/sourcedata/freesurfer]
      [--out output/qc/freesurfer_euler] [--final-subjects output/connectivity/group/<name>/subjects.tsv]
"""
import argparse
import re
from pathlib import Path

import pandas as pd


def holes(stats: Path) -> dict:
    found = dict(re.findall(r'# Measure (lh|rh)SurfaceHoles, \w+, [^,]+, (\d+),', stats.read_text()))
    return {f'{h}_holes': int(found[h]) for h in ('lh', 'rh')}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--freesurfer-dir', type=Path, default=Path('output/fmriprep/sourcedata/freesurfer'))
    ap.add_argument('--out', type=Path, default=Path('output/qc/freesurfer_euler'))
    ap.add_argument('--final-subjects', type=Path, default=None,
                    help='subjects.tsv of a node set, to mark who is in the final sample')
    ap.add_argument('--fence-k', type=float, default=3.0)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in sorted(a.freesurfer_dir.glob('sub-*')):
        stats = d / 'stats' / 'aseg.stats'
        if stats.exists():
            rows.append({'subject': d.name.split('_ses-')[0], 'freesurfer_subject': d.name, **holes(stats)})
    if not rows:
        raise SystemExit(f'No */stats/aseg.stats under {a.freesurfer_dir}.')
    t = pd.DataFrame(rows)
    for h in ('lh', 'rh'):
        t[f'euler_{h}'] = 2 - 2 * t[f'{h}_holes']
    t['euler_mean'] = (t['euler_lh'] + t['euler_rh']) / 2
    q1, q3 = t['euler_mean'].quantile([.25, .75])
    fence = q1 - a.fence_k * (q3 - q1)
    t['euler_outlier'] = t['euler_mean'] < fence
    if a.final_subjects:
        t['in_final_sample'] = t['subject'].isin(set(pd.read_csv(a.final_subjects, sep='\t')['subject']))
    t.to_csv(a.out / 'freesurfer_euler.tsv', sep='\t', index=False)
    print(f'{len(t)} FreeSurfer subjects. Mean Euler number: median {t.euler_mean.median():.0f}, '
          f'IQR {q1:.0f} to {q3:.0f}, range {t.euler_mean.min():.0f} to {t.euler_mean.max():.0f}; fence {fence:.0f}.')
    print(f'{int(t.euler_outlier.sum())} below the fence (look at their segmentation figures):')
    print(t.loc[t.euler_outlier].sort_values('euler_mean').drop(columns=['lh_holes', 'rh_holes']).to_string(index=False))
    print(f'Wrote {a.out / "freesurfer_euler.tsv"}')


if __name__ == '__main__':
    main()
