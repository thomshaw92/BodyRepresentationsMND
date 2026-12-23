"""
Compare two distortion corrections, each run through fMRIPrep and the
first-level GLM with `array.sbatch`, in the same sessions.

For each "vsOthers" contrast, takes the 3 cm3 with the highest z around
the contralateral central sulcus in each arm, and reports the second arm
minus the first, for each field strength:

    gm       grey matter probability at those voxels. Neither correction
             uses the task, so the arm with the higher value is the more
             accurate one.
    y_shift  how far their centre moves along y (mm). This is the offset
             between sessions if only some of them get the second arm.
    shift    distance between the centres (mm). Never zero: compare it
             with a repeat of the same correction (arms syn and syn-rep).

Values are averaged within each person; intervals are 95% bootstrap
intervals over people. The CSV has subject labels, so keep it with the data.

Usage: python sdc-sensitivity.py <project folder> <sdc.tsv> <output.csv> [syn fmap]
"""
import json
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from nilearn.image import resample_to_img

CONTRASTS = ('LAvsOthers', 'LFvsOthers', 'LHvsOthers', 'LPvsOthers', 'RAvsOthers', 'RFvsOthers', 'RHvsOthers')
SPACE = 'space-MNI152NLin2009cAsym'
VOLUME = 3000  # mm3
# A box in MNI mm: above the cerebellum and Sylvian fissure. If a result turns
# on its edges, use each person's precentral and paracentral labels instead.
Y, Z = (-50, 10), (20, 85)


def folder(project, tool, arm, sub, ses):
    return Path(project) / 'derivatives' / (tool if arm == 'syn' else f'{tool}-{arm}') / 'output' / sub / ses


def measure(project, arm, sub, ses, run):
    """Grey matter probability and centre of the top voxels of each contrast."""
    path = folder(project, 'nilearn', arm, sub, ses) / 'func' / f'{run}_{SPACE}_desc-z_score-unmasked_stats.nii.gz'
    img = nib.load(path)
    labels = json.loads(Path(str(path).replace('.nii.gz', '.json')).read_text())['volume_labels']
    gm_path, = folder(project, 'fmriprep', arm, sub, ses).glob(f'anat/*{SPACE}_label-GM_probseg.nii.gz')
    gm = resample_to_img(gm_path, img.slicer[..., 0], force_resample=True, copy_header=True).get_fdata().ravel()
    x, y, z = nib.affines.apply_affine(img.affine, np.indices(img.shape[:3]).reshape(3, -1).T).T
    box = (y > Y[0]) & (y < Y[1]) & (z > Z[0]) & (z < Z[1])
    n_voxels = round(VOLUME / abs(np.linalg.det(img.affine[:3, :3])))
    results = []
    for contrast in CONTRASTS:
        side = {'LP': box, 'R': box & (x < 0), 'L': box & (x > 0)}['LP' if contrast[:2] == 'LP' else contrast[0]]
        stat = np.where(side, img.dataobj[..., labels.index(contrast)].ravel(), -np.inf)
        top = np.argsort(stat)[-n_voxels:]
        results.append((gm[top].mean(), x[top].mean(), y[top].mean(), z[top].mean()))
    return np.array(results)


def compare(project, sessions, arms):
    rows = []
    for sub, ses in sessions:
        func = folder(project, 'nilearn', arms[0], sub, ses) / 'func'
        for path in sorted(func.glob('*_desc-z_score-unmasked_stats.nii.gz')):
            run = path.name.split(f'_{SPACE}')[0]
            bold = next((Path(project) / 'bids' / sub / ses / 'func').glob(f'{run}*_bold.json'))
            change = measure(project, arms[1], sub, ses, run) - measure(project, arms[0], sub, ses, run)
            rows += [{'sub': sub, 'ses': ses, 'run': run, 'contrast': contrast, 'gm': gm, 'y_shift': y,
                      'shift': np.linalg.norm((x, y, z)), 'field': round(json.loads(bold.read_text())['MagneticFieldStrength'])}
                     for contrast, (gm, x, y, z) in zip(CONTRASTS, change)]
    return pd.DataFrame(rows)


def summarise(df):
    measures = ['gm', 'y_shift', 'shift']
    sessions = df.groupby(['field', 'sub', 'ses'])[measures].mean()
    rng = np.random.default_rng(0)
    rows = []
    for field, people in sessions.groupby(['field', 'sub']).mean().groupby('field'):
        for name in measures:
            values = people[name].to_numpy()
            low, high = np.percentile(rng.choice(values, (10000, len(values))).mean(axis=1), [2.5, 97.5])
            rows.append({'field (T)': field, 'measure': name, 'mean': values.mean(), 'CI low': low, 'CI high': high,
                         'n (people)': len(values), 'n (sessions)': len(sessions.loc[field])})
    return pd.DataFrame(rows)


if __name__ == '__main__':
    project, listing, output = sys.argv[1:4]
    results = compare(project, [line.split('\t') for line in Path(listing).read_text().splitlines()], sys.argv[4:6] or ['syn', 'fmap'])
    results.to_csv(output, index=False)
    print(summarise(results).to_string(index=False, float_format='%.3f'))
