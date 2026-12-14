"""Quick motion screen on the raw (not motion-corrected) BOLD runs, for picking pilot subjects.

A good pilot covers the variety in the dataset: each scanner make and protocol, and at least one
high-motion run. This screen finds the high-motion candidates before anything has been processed.
It is not a QC metric for exclusions; fMRIPrep and XCP-D give the real FD and DVARS later.

Per run, inside a crude intensity mask, after skipping the first volumes:
  - DVARS as percent of the global mean signal (frame-to-frame RMS change);
  - displacement of the intensity center of mass between frames, in mm (misses most rotation,
    but big head jerks show up);
  - temporal SNR of the raw data.
Read-only; only the TSV is written.

Usage: python scripts/qc/raw_motion_screen.py <bids_root> <out_tsv> [--task rest] [--skip 5] [--limit N] [--workers 8]
"""
import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd


def screen(nii: Path, skip: int) -> dict:
    img = nib.load(str(nii))
    data = np.asarray(img.dataobj, dtype=np.float32)
    js = nii.with_name(nii.name.removesuffix('.gz').removesuffix('.nii') + '.json')
    tr = json.loads(js.read_text()).get('RepetitionTime') if js.exists() else float(img.header.get_zooms()[3])

    data = data[..., skip:]  # non-steady-state volumes would inflate the numbers
    mean = data.mean(axis=-1)
    mask = mean > 0.3 * np.percentile(mean, 98)
    ts = data[mask]
    dvars = 100 * np.sqrt(np.mean(np.diff(ts, axis=1) ** 2, axis=0)) / ts.mean()

    ijk = np.argwhere(mask)
    w = ts / ts.sum(axis=0, keepdims=True)
    com_mm = img.affine[:3, :3] @ (ijk.T @ w)
    disp = np.linalg.norm(np.diff(com_mm, axis=1), axis=0)
    sd = ts.std(axis=1)
    tsnr = np.median(ts.mean(axis=1)[sd > 0] / sd[sd > 0])
    return {
        'subject': nii.name.split('_')[0], 'file': nii.name, 'TR': tr, 'nvols': img.shape[3],
        'dvars_median_pct': round(float(np.median(dvars)), 4),
        'dvars_p95_pct': round(float(np.percentile(dvars, 95)), 4),
        'com_disp_mean_mm': round(float(disp.mean()), 4),
        'com_disp_max_mm': round(float(disp.max()), 4),
        'n_com_jumps_gt_0p3mm': int((disp > 0.3).sum()),
        'raw_tsnr_median': round(float(tsnr), 2),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('bids_root', type=Path)
    ap.add_argument('out_tsv', type=Path)
    ap.add_argument('--task', default='rest')
    ap.add_argument('--skip', type=int, default=5, help='volumes to skip at the start')
    ap.add_argument('--limit', type=int, default=None)
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    files = sorted(a.bids_root.glob(f'sub-*/**/func/*_task-{a.task}_*bold.nii*'))[:a.limit]
    print(f'Screening {len(files)} raw BOLD runs.')
    rows, t0 = [], time.time()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures = {pool.submit(screen, f, a.skip): f for f in files}
        for i, fut in enumerate(as_completed(futures), 1):
            try:
                rows.append(fut.result())
            except Exception as e:
                print(f'  could not screen {futures[fut].name}: {e!r}')
            if i % 25 == 0:
                print(f'  {i}/{len(files)} done, {time.time() - t0:.0f} s in')
    a.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).sort_values('subject').to_csv(a.out_tsv, sep='\t', index=False)
    print(f'Wrote {len(rows)} rows to {a.out_tsv} in {time.time() - t0:.0f} s.')


if __name__ == '__main__':
    main()
