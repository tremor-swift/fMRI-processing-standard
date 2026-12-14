"""Group QC of the fMRIPrep outputs: motion, a censoring preview, registration, and recon-all status.

One row per subject. Reads the fMRIPrep confounds, BOLD sidecars, summary reports, and FreeSurfer
status logs, plus scanner fields (Manufacturer, ManufacturersModelName,
MultibandAccelerationFactor) from the BIDS input sidecars.

Besides fMRIPrep's framewise displacement (FD, Power 2012, 50 mm head radius), it also computes FD
after low-pass filtering the six motion traces at 0.1 Hz (Gratton 2020; the filter XCP-D applies
with --motion-filter-type lp). Breathing makes the motion traces oscillate without the head moving,
most visibly at short TR; comparing the two shows how much of the FD in each protocol is breathing.
This is for choosing the censoring rules; it does not change any output.

The censoring numbers mirror the XCP-D settings (FD threshold, non-steady-state volumes dropped,
minimum clean time), so the minimum-data rule can be previewed before XCP-D runs. Once XCP-D has
run, its own numbers are the reference. Flags: mean FD over --mean-fd-limit (exclusion rule), and
any single FD over --review-fd (look at the report; not an automatic exclusion).

Assumes one resting-state run per subject (the script stops if it finds more).

Usage, from the repository root:
  python scripts/qc/fmriprep_group_qc.py [--fmriprep-dir output/fmriprep] [--bids-dir output/bids_input]
      [--subjects cohort/subjects_all.txt] [--task rest] [--out output/qc/fmriprep_group]
"""
import argparse
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt

MOTION = ['trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z']


def power_fd(motion: np.ndarray, radius: float) -> np.ndarray:
    """FD per frame (first frame 0), as in fMRIPrep and XCP-D."""
    d = np.abs(np.diff(motion, axis=0))
    d[:, 3:] *= radius
    return np.concatenate([[0.0], d.sum(axis=1)])


def lowpass(motion: np.ndarray, tr: float, cutoff_hz: float = 0.1, order: int = 4) -> np.ndarray:
    """Zero-phase Butterworth low-pass on each motion trace (XCP-D uses order 4, split over filtfilt)."""
    b, a = butter(order // 2, cutoff_hz, btype='lowpass', fs=1.0 / tr)
    return filtfilt(b, a, motion, axis=0, padtype='constant', padlen=motion.shape[0] - 1)


def censoring(fd: np.ndarray, n_dummy: int, tr: float, thresh: float, min_time: float) -> dict:
    kept = fd[n_dummy:]
    n_cens = int(np.sum(kept > thresh))
    retained = (len(kept) - n_cens) * tr
    return {'n_censored': n_cens, 'retained_s': retained, 'passes_min_time': retained >= min_time}


def bids_sidecar(bids: Path, sub: str, task: str) -> dict:
    """Metadata of the subject's BOLD run, with top-level inheritance."""
    meta = {}
    top = bids / f'task-{task}_bold.json'
    if top.exists():
        meta.update(json.loads(top.read_text()))
    runs = sorted((bids / sub).glob(f'**/func/*task-{task}_*bold.json')) if bids else []
    if runs:
        meta.update(json.loads(runs[0].read_text()))
    return meta


def one_subject(a, sub: str) -> dict:
    subdir = a.fmriprep_dir / sub
    confs = sorted(subdir.glob(f'**/func/*task-{a.task}_*desc-confounds_timeseries.tsv'))
    if not confs:
        return {'subject': sub, 'fmriprep_done': False}
    if len(confs) > 1:
        raise RuntimeError(f'{sub}: {len(confs)} runs of task {a.task}; this script assumes one per subject.')
    conf_f = confs[0]
    conf = pd.read_csv(conf_f, sep='\t')
    prefix = conf_f.name.split('_desc-confounds')[0]
    raw = bids_sidecar(a.bids_dir, sub, a.task) if a.bids_dir else {}

    tr = None
    for js in sorted(conf_f.parent.glob(f'{prefix}_*desc-preproc_bold.json')):
        tr = json.loads(js.read_text()).get('RepetitionTime')
        if tr:
            break
    tr = float(tr or raw.get('RepetitionTime') or np.nan)
    n_dummy = sum(c.startswith('non_steady_state_outlier') for c in conf.columns)

    reg = ''
    summ_f = next(iter(sorted(subdir.glob(f'figures/*task-{a.task}_*desc-summary_bold.html'))), None)
    if summ_f is not None:
        summ = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', summ_f.read_text(errors='replace')))
        m = re.search(r'Registration: (.*?) (Non-steady|Note|Confounds|$)', summ)
        reg = m.group(1).strip() if m else ''
    bad = ('fail', 'rejected', 'mri_coreg')
    bbr_ok = (('bbregister' in reg or 'boundary-based' in reg.lower()) and not any(w in reg.lower() for w in bad)) \
        if reg else np.nan

    fs_root = a.fmriprep_dir / 'sourcedata' / 'freesurfer'
    fs_dirs = [d for d in [fs_root / sub, *sorted(fs_root.glob(f'{sub}_ses-*'))] if d.is_dir()]
    if fs_dirs:
        logs = [d / 'scripts' / 'recon-all-status.log' for d in fs_dirs]
        fs_ok = all(p.exists() and 'finished without error' in p.read_text(errors='replace').strip().splitlines()[-1]
                    for p in logs)
    else:
        fs_ok = np.nan

    motion = conf[MOTION].to_numpy(dtype=float)
    fd = conf['framewise_displacement'].fillna(0).to_numpy(dtype=float)
    after = fd[n_dummy:]
    raw_c = censoring(fd, n_dummy, tr, a.fd_thresh, a.min_time)
    row = {
        'subject': sub, 'fmriprep_done': True,
        'manufacturer': raw.get('Manufacturer'), 'model': raw.get('ManufacturersModelName'),
        'mb_factor': raw.get('MultibandAccelerationFactor', 1 if raw else None), 'TR': tr,
        'n_vols': len(conf), 'n_nonsteady': n_dummy,
        'mean_fd': after.mean(), 'median_fd': np.median(after), 'max_fd': after.max(),
        'mean_fd_per_s': after.mean() / tr,
        'n_censored': raw_c['n_censored'], 'pct_censored': 100 * raw_c['n_censored'] / len(after),
        'retained_s': raw_c['retained_s'], 'passes_min_time': raw_c['passes_min_time'],
        'max_abs_trans_mm': np.abs(motion[:, :3]).max(),
        'max_abs_rot_deg': np.degrees(np.abs(motion[:, 3:]).max()),
        'max_std_dvars_after_dummies': conf['std_dvars'].iloc[max(n_dummy, 1):].max(),
        'mean_fd_over_limit': after.mean() > a.mean_fd_limit,
        'needs_visual_review': after.max() > a.review_fd,
        'registration': reg, 'bbr_ok': bbr_ok, 'reconall_ok': fs_ok,
    }
    if np.isfinite(tr) and 0.1 < 0.5 / tr:  # the 0.1 Hz filter needs a Nyquist frequency above 0.1 Hz
        fd_lp = power_fd(lowpass(motion, tr), a.radius)
        lp_c = censoring(fd_lp, n_dummy, tr, a.fd_thresh, a.min_time)
        row.update({'mean_fd_lp': fd_lp[n_dummy:].mean(), 'max_fd_lp': fd_lp[n_dummy:].max(),
                    'n_censored_lp': lp_c['n_censored'], 'retained_s_lp': lp_c['retained_s'],
                    'passes_min_time_lp': lp_c['passes_min_time']})
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--fmriprep-dir', type=Path, default=Path('output/fmriprep'))
    ap.add_argument('--bids-dir', type=Path, default=Path('output/bids_input'),
                    help='BIDS input, for scanner fields; pass "" to skip')
    ap.add_argument('--subjects', type=Path, default=None, help='subject list (default: every sub-* folder)')
    ap.add_argument('--task', default='rest')
    ap.add_argument('--out', type=Path, default=Path('output/qc/fmriprep_group'))
    ap.add_argument('--fd-thresh', type=float, default=0.5, help='FD censoring threshold (mm), as in XCP-D')
    ap.add_argument('--min-time', type=float, default=300.0, help='minimum clean time (s), as in XCP-D')
    ap.add_argument('--mean-fd-limit', type=float, default=0.55, help='mean FD exclusion limit (mm)')
    ap.add_argument('--review-fd', type=float, default=5.0, help='any FD above this flags a visual review (mm)')
    ap.add_argument('--radius', type=float, default=50.0, help='head radius for FD (mm)')
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    a.bids_dir = a.bids_dir if str(a.bids_dir) not in ('', '.') and a.bids_dir.is_dir() else None
    if a.subjects:
        subs = [f'sub-{s.strip().removeprefix("sub-")}' for s in a.subjects.read_text().splitlines() if s.strip()]
    else:
        subs = sorted(p.name for p in a.fmriprep_dir.glob('sub-*') if p.is_dir())
    print(f'Reading fMRIPrep outputs for {len(subs)} subjects.')
    with ThreadPoolExecutor(a.workers) as ex:
        df = pd.DataFrame(list(ex.map(lambda s: one_subject(a, s), subs)))
    a.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out / 'fmriprep_group_qc.tsv', sep='\t', index=False, float_format='%.4f')
    done = df[df['fmriprep_done']]
    print(f'Wrote {len(df)} rows to {a.out / "fmriprep_group_qc.tsv"}: {len(done)} with fMRIPrep outputs.')
    if len(done):
        print(f'  under {a.min_time:g} s of clean data: {int((~done["passes_min_time"].astype(bool)).sum())}; '
              f'mean FD over {a.mean_fd_limit:g} mm: {int(done["mean_fd_over_limit"].astype(bool).sum())}; '
              f'needs visual review: {int(done["needs_visual_review"].astype(bool).sum())}; '
              f'recon-all not finished: {int((done["reconall_ok"] == False).sum())}; '  # noqa: E712
              f'BBR not used: {int((done["bbr_ok"] == False).sum())}')  # noqa: E712


if __name__ == '__main__':
    main()
