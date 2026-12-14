"""Package a volumetric parcellation as a BIDS-Atlas dataset that XCP-D can read.

XCP-D (checked for 26.2.0) reads an external atlas only from a folder laid out like this:

  <out>/dataset_description.json        DatasetType must be "derivative"
  <out>/atlas-<name>_description.json   must exist (XCP-D copies it; the contents are not checked)
  <out>/tpl-<template>/tpl-<template>_atlas-<name>[_res-<res>]_dseg.nii.gz
  <out>/tpl-<template>/tpl-<template>_atlas-<name>[_res-<res>]_dseg.tsv    needs index and name
  <out>/tpl-<template>/tpl-<template>_atlas-<name>[_res-<res>]_dseg.json

The label values in the image are never changed. The script also
  - checks that every label in the image has a row in the table, and the other way round;
  - adds each parcel's centroid (x_mm, y_mm, z_mm, world coordinates) and voxel count, which the
    group step copies into nodes.tsv (for distance-dependence QC and for plotting);
  - adds a hemisphere column from the centroid (x < 0 is left) and reports every parcel whose
    name says the other side. With --fix-hemisphere-names it rewrites those names; the original
    name stays in original_name. Merged atlases can carry swapped side labels: in the one I used,
    every cerebellar name had left and right swapped;
  - sets qform equal to sform, so every reader sees the same grid.
Extra columns in the label table (network, structure, color, ...) are kept as they are.

The atlas must be drawn on the grid that fMRIPrep writes the BOLD data to (OUTPUT_SPACE in the
config). XCP-D then uses the parcels as drawn, with no resampling of the labels.

Usage:
  python scripts/atlas/make_bids_atlas.py --image atlas.nii.gz --labels labels.tsv --name MyAtlas \
      --template MNI152NLin6Asym --res 2 --out output/atlas [--fix-hemisphere-names] \
      [--description "..."] [--reference "Author (year) Journal"] [--reference ...]

The label table can be a TSV or CSV with an index column and a name column (common spellings are
recognized), or a plain text file with one "<index> <name>" pair per line and no header.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage

INDEX_COLS = ['index', 'label_index', 'parcellation_number', 'value', 'id', 'label']
NAME_COLS = ['name', 'label_name', 'roi_name', 'region', 'roi', 'label']
SIDES = {'l': 'r', 'r': 'l', 'lh': 'rh', 'rh': 'lh', 'left': 'right', 'right': 'left'}


def code_version() -> str:
    """Commit of this code, marked -dirty if the script has uncommitted edits."""
    here = Path(__file__).resolve().parent

    def git(*args):
        try:
            return subprocess.run(['git', *args], cwd=here, capture_output=True, text=True).stdout.strip()
        except OSError:
            return ''
    commit = git('rev-parse', '--short', 'HEAD') or 'unknown'
    dirty = git('status', '--porcelain', '--', Path(__file__).name)
    return commit + ('-dirty' if dirty else '')


def read_labels(path: Path) -> pd.DataFrame:
    if path.suffix.lower() in ('.tsv', '.csv'):
        df = pd.read_csv(path, sep='\t' if path.suffix.lower() == '.tsv' else ',')
        lower = {c.lower(): c for c in df.columns}
        idx = next((lower[c] for c in INDEX_COLS if c in lower), None)
        if idx is None:
            sys.exit(f'No index column in {path}. Columns: {list(df.columns)}. Expected one of {INDEX_COLS}.')
        name = next((lower[c] for c in NAME_COLS if c in lower and lower[c] != idx), None)
        if name is None:
            sys.exit(f'No name column in {path}. Columns: {list(df.columns)}. Expected one of {NAME_COLS}.')
        df = df.rename(columns={idx: 'index', name: 'name'})
    else:
        rows = []
        for line in path.read_text().splitlines():
            if line.strip() and not line.lstrip().startswith('#'):
                i, n = line.split(maxsplit=1)
                rows.append({'index': int(i), 'name': n.strip()})
        df = pd.DataFrame(rows)
    df['index'] = df['index'].astype(int)
    df['name'] = df['name'].astype(str).str.strip()
    if (df['index'] == 0).any():
        print('Dropping the row for label 0 (background).')
        df = df[df['index'] != 0]
    if df['index'].duplicated().any():
        sys.exit(f'Duplicate label values in {path}: {df.loc[df["index"].duplicated(), "index"].tolist()}')
    return df.reset_index(drop=True)


def side_in_name(name: str):
    """(position of the side token, its side 'L' or 'R') if exactly one token names a side."""
    tokens = re.split(r'([-_.\s])', name)
    hits = [i for i, t in enumerate(tokens) if t.lower() in SIDES]
    if len(hits) != 1:
        return None, None
    return hits[0], tokens[hits[0]].lower()[0].upper()


def flip_side(name: str) -> str:
    tokens = re.split(r'([-_.\s])', name)
    pos, _ = side_in_name(name)
    tok = tokens[pos]
    new = SIDES[tok.lower()]
    if tok.isupper():
        new = new.upper()
    elif tok[0].isupper():
        new = new.capitalize()
    tokens[pos] = new
    return ''.join(tokens)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--image', type=Path, required=True, help='parcellation image (integer labels)')
    ap.add_argument('--labels', type=Path, required=True, help='label table: TSV, CSV, or "index name" text')
    ap.add_argument('--name', required=True, help='atlas name (letters and digits only), used in --atlases')
    ap.add_argument('--template', default='MNI152NLin6Asym', help='TemplateFlow name of the grid the atlas is on')
    ap.add_argument('--res', default=None, help='TemplateFlow resolution label, e.g. 2 (optional)')
    ap.add_argument('--out', type=Path, default=Path('output/atlas'))
    ap.add_argument('--fix-hemisphere-names', action='store_true',
                    help='rename parcels whose side label disagrees with their centroid')
    ap.add_argument('--description', default='', help='one-line description of the atlas')
    ap.add_argument('--reference', action='append', default=[], help='citation; repeat for several')
    args = ap.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9]+', args.name):
        sys.exit('--name may hold only letters and digits (it becomes a BIDS entity value).')

    img = nib.load(str(args.image))
    raw = np.asanyarray(img.dataobj)
    if raw.ndim != 3:
        sys.exit(f'Expected a 3D image, got shape {raw.shape}.')
    if not np.array_equal(raw, np.round(raw)):
        sys.exit('The image holds non-integer values; a parcellation must hold integer labels.')
    data = raw if np.issubdtype(raw.dtype, np.integer) else raw.astype(np.int32)

    table = read_labels(args.labels)
    in_image = set(np.unique(data).tolist()) - {0}
    in_table = set(table['index'])
    if in_image - in_table:
        sys.exit(f'Labels in the image but not in the table: {sorted(in_image - in_table)[:20]}')
    if in_table - in_image:
        sys.exit(f'Labels in the table but not in the image: {sorted(in_table - in_image)[:20]}')
    table = table.sort_values('index').reset_index(drop=True)
    labels = table['index'].to_numpy()

    ones = np.ones(data.shape)
    com = np.array(ndimage.center_of_mass(ones, data, labels))
    xyz = nib.affines.apply_affine(img.affine, com)
    nvox = np.asarray(ndimage.sum(ones, data, labels)).astype(int)

    out = table.copy()
    out['hemisphere'] = np.where(xyz[:, 0] < 0, 'L', 'R')
    out['x_mm'], out['y_mm'], out['z_mm'] = xyz.round(2).T
    out['n_voxels'] = nvox
    out['original_name'] = table['name']
    mismatch = []
    for i, name in enumerate(table['name']):
        _, side = side_in_name(name)
        if side is not None and side != out.at[i, 'hemisphere']:
            mismatch.append(i)
            if args.fix_hemisphere_names:
                out.at[i, 'name'] = flip_side(name)
    out['name_changed'] = out['name'] != out['original_name']
    if mismatch:
        verb = 'renamed' if args.fix_hemisphere_names else 'NOT renamed (add --fix-hemisphere-names to rename)'
        print(f'{len(mismatch)} parcel names say the other side from their centroid; {verb}:')
        print(out.loc[mismatch, ['index', 'original_name', 'name', 'x_mm']].to_string(index=False))
    if out['name'].duplicated().any():
        sys.exit(f'Parcel names are not unique: {sorted(out.loc[out["name"].duplicated(), "name"])}. '
                 'XCP-D and graph tools need one name per node.')
    small = out[out['n_voxels'] < 50]
    if len(small):
        print(f'Note: {len(small)} parcels have fewer than 50 voxels; their signal will be noisy and '
              'they are the first to fall under the coverage threshold.')

    tpl_dir = args.out / f'tpl-{args.template}'
    tpl_dir.mkdir(parents=True, exist_ok=True)
    stem = f'tpl-{args.template}_atlas-{args.name}' + (f'_res-{args.res}' if args.res else '') + '_dseg'

    # Same data, with qform and sform equal (code 4 = MNI for MNI templates, 2 = aligned otherwise).
    code = 4 if args.template.startswith('MNI') else 2
    hdr = img.header.copy()
    hdr.set_data_dtype(data.dtype)
    out_img = nib.Nifti1Image(data, img.affine, hdr)
    out_img.set_sform(img.affine, code=code)
    out_img.set_qform(img.affine, code=code)
    nib.save(out_img, str(tpl_dir / f'{stem}.nii.gz'))
    check = np.asanyarray(nib.load(str(tpl_dir / f'{stem}.nii.gz')).dataobj)
    assert np.array_equal(check, data), 'written image differs from the source'
    out.to_csv(tpl_dir / f'{stem}.tsv', sep='\t', index=False)

    zooms = img.header.get_zooms()[:3]
    title = args.description or f'{args.name} parcellation'
    (tpl_dir / f'{stem}.json').write_text(json.dumps({
        'Name': title,
        'Description': f'{len(out)} parcels on the {args.template} grid. Label values unchanged from '
                       f'{args.image.name}; see original_name for any renamed parcel.',
        'Resolution': f'{" x ".join(f"{z:g}" for z in zooms)} mm voxels, grid {" x ".join(map(str, data.shape))}',
        'References': args.reference,
    }, indent=2) + '\n')
    (args.out / f'atlas-{args.name}_description.json').write_text(json.dumps({
        'Name': title,
        'Description': f'{len(out)} parcels. Packaged by scripts/atlas/make_bids_atlas.py.',
        'ReferencesAndLinks': args.reference,
    }, indent=2) + '\n')
    (args.out / 'dataset_description.json').write_text(json.dumps({
        'Name': f'{args.name} atlas, BIDS-Atlas packaging',
        'BIDSVersion': '1.10.0',
        'DatasetType': 'derivative',
        'GeneratedBy': [{
            'Name': 'make_bids_atlas.py',
            'Version': code_version(),
            'Description': f'python {sys.version.split()[0]}, nibabel {nib.__version__}, numpy {np.__version__}',
        }],
        'SourceDatasets': [{'URL': args.image.name}],
    }, indent=2) + '\n')

    print(f'Wrote {stem}.nii.gz/.tsv/.json to {tpl_dir} and atlas-{args.name}_description.json to {args.out}.')
    print(f'{len(out)} parcels, grid {data.shape}, voxels {tuple(round(float(z), 3) for z in zooms)} mm, '
          f'{int(out["name_changed"].sum())} names changed.')
    print(f'Make sure OUTPUT_SPACE in config/config.sh is {args.template}'
          + (f':res-{args.res}' if args.res else '') + ' so the BOLD data land on this grid.')


if __name__ == '__main__':
    main()
