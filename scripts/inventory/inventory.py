"""Inventory the acquisition metadata and NIfTI headers of every BOLD and T1w file. Read-only.

Run this before anything else on a new dataset. It is how you find the problems that change
processing choices: missing SliceTiming or PhaseEncodingDirection (common in Philips data
converted from DICOM), several protocols in one dataset (TR, multiband factor, number of volumes),
odd orientations, mismatched qform and sform, and sidecar fields that could identify a person or
a scan date (recorded only as present or absent, never copied).

Writes bold_inventory.tsv and t1w_inventory.tsv to the output folder.

Usage: python scripts/inventory/inventory.py <bids_root> <out_dir> [--task rest] [--workers 8]
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import pandas as pd

# Fields that could identify a person or a scan date. Only whether they exist is recorded.
SENSITIVE = ['AcquisitionDateTime', 'AcquisitionDate', 'ContentDate', 'SeriesDate', 'StudyDate',
             'PatientBirthDate', 'PatientName', 'PatientID', 'PatientSex', 'PatientAge', 'PatientWeight',
             'AccessionNumber', 'InstitutionAddress', 'ReferringPhysicianName', 'StudyInstanceUID']


def entity(name: str, key: str) -> str:
    return next((p[len(key) + 1:] for p in name.split('_') if p.startswith(f'{key}-')), '')


def describe(nii: Path) -> dict:
    stem = nii.name.removesuffix('.gz').removesuffix('.nii')
    js = nii.with_name(stem + '.json')
    sidecar = json.loads(js.read_text()) if js.exists() else {}
    hdr = nib.load(str(nii)).header
    shape, zooms = hdr.get_data_shape(), hdr.get_zooms()
    st = sidecar.get('SliceTiming')
    return {
        'subject': nii.name.split('_')[0],
        'session': entity(nii.name, 'ses'),
        'file': nii.name,
        'acq': entity(nii.name, 'acq'),
        'has_sidecar': js.exists(),
        'manufacturer': sidecar.get('Manufacturer'),
        'model': sidecar.get('ManufacturersModelName'),
        'software': sidecar.get('SoftwareVersions'),
        'field': sidecar.get('MagneticFieldStrength'),
        'series': sidecar.get('SeriesDescription'),
        'TR': sidecar.get('RepetitionTime'),
        'TE': sidecar.get('EchoTime'),
        'TI': sidecar.get('InversionTime'),
        'flip': sidecar.get('FlipAngle'),
        'dims': 'x'.join(str(s) for s in shape[:3]),
        'nvols': shape[3] if len(shape) > 3 else 1,
        'vox': 'x'.join(f'{z:.2f}' for z in zooms[:3]),
        'n_slices_hdr': shape[2],
        'slicetiming_len': len(st) if st else 0,
        'slicetiming_max': max(st) if st else None,
        'mb_factor': sidecar.get('MultibandAccelerationFactor'),
        'pe_dir': sidecar.get('PhaseEncodingDirection'),
        'trt': sidecar.get('TotalReadoutTime'),
        'ees': sidecar.get('EffectiveEchoSpacing'),
        'grappa': sidecar.get('ParallelReductionFactorInPlane'),
        'task_name': sidecar.get('TaskName'),
        'qform_code': int(hdr['qform_code']),
        'sform_code': int(hdr['sform_code']),
        'orient': ''.join(nib.aff2axcodes(hdr.get_best_affine())),
        'sensitive_keys': ';'.join(k for k in SENSITIVE if k in sidecar),
    }


def sweep(root: Path, out: Path, patterns: list, name: str, workers: int):
    files = sorted({f for p in patterns for f in root.glob(p)})
    print(f'Reading {len(files)} {name} headers.')
    rows, errors = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(describe, f): f for f in files}
        for fut, f in futures.items():
            try:
                rows.append(fut.result())
            except Exception as e:  # keep going, report at the end
                errors.append((f.name, repr(e)))
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(['subject', 'session', 'file'])
    df.to_csv(out / f'{name}_inventory.tsv', sep='\t', index=False)
    print(f'  done: {len(df)} rows, {len(errors)} errors')
    for e in errors:
        print('  ERROR', *e)
    if len(df):
        print(f'  missing sidecar: {int((~df.has_sidecar).sum())}; no SliceTiming: {int((df.slicetiming_len == 0).sum())}; '
              f'no PhaseEncodingDirection: {int(df.pe_dir.isna().sum())}; '
              f'with possibly identifying fields: {int((df.sensitive_keys != "").sum())}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('bids_root', type=Path)
    ap.add_argument('out_dir', type=Path)
    ap.add_argument('--task', default='rest')
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    sweep(a.bids_root, a.out_dir, [f'sub-*/**/func/*_task-{a.task}_*bold.nii.gz', f'sub-*/**/func/*_task-{a.task}_*bold.nii'],
          'bold', a.workers)
    sweep(a.bids_root, a.out_dir, ['sub-*/**/anat/*_T1w.nii.gz', 'sub-*/**/anat/*_T1w.nii'], 't1w', a.workers)


if __name__ == '__main__':
    main()
