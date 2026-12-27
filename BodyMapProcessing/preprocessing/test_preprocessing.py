"""
Checks on synthetic data. Needs GNU getopt (any Linux).
Usage: python test_preprocessing.py
"""
import importlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from nilearn.glm.first_level import make_first_level_design_matrix

HERE = Path(__file__).resolve().parent
SPACE = 'space-MNI152NLin2009cAsym'
AFFINE = np.array([[4., 0, 0, -78], [0, 4, 0, -58], [0, 0, 4, 10], [0, 0, 0, 1]])


def write(path, content=''):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content if isinstance(content, str) else json.dumps(content))


def image(path, data, sidecar, affine=AFFINE):
    write(Path(f'{path}.json'), sidecar)
    nib.save(nib.Nifti1Image(np.asarray(data, dtype=np.float32), affine), f'{path}.nii.gz')


def add_session(bids, sub, ses, field=7, voxel=.75, direction='j-', reverse=None, run='_run-1', events='lips', t1ws=('_run-1',)):
    folder, name = bids / sub / ses, f'{sub}_{ses}'
    for label in t1ws:
        image(folder / f'anat/{name}{label}_T1w', np.zeros((2, 2, 2)), {'MagneticFieldStrength': field}, np.diag([voxel] * 3 + [1]))
    bold = f'{name}_task-bodyloc{run}_bold'
    for part in {bold, bold.replace('_part-mag', '_part-phase')}:
        image(folder / f'func/{part}', np.zeros((2, 2, 2)), {'PhaseEncodingDirection': direction, 'MagneticFieldStrength': field})
    if events:
        write(folder / f'func/{name}_task-bodyloc{run}_events.tsv'.replace('_part-mag', ''), events)
    if reverse:
        image(folder / f'fmap/{name}_dir-PA_epi', np.zeros((2, 2, 2)),
              {'PhaseEncodingDirection': reverse, 'IntendedFor': [f'{ses}/func/{bold}.nii.gz']})


def test_job_lists(tmp):
    add_session(tmp, 'sub-1', 'ses-1', reverse='j')
    add_session(tmp, 'sub-1', 'ses-2', field=6.98, voxel=1, t1ws=['_rec-B1corr'], reverse='j-')
    add_session(tmp, 'sub-1', 'ses-3', field=2.89, voxel=1, run='_dir-AP_run-1_part-mag')
    add_session(tmp, 'sub-2', 'ses-1', direction='i', reverse='j', events='rest_deadTRs')
    add_session(tmp, 'sub-3', 'ses-1', t1ws=['_run-1', '_run-2'])
    add_session(tmp, 'sub-4', 'ses-1', events=None)
    lists = importlib.import_module('make-job-lists').make_lists(tmp)
    assert lists['sdc'] == [('sub-1', 'ses-1')]
    assert lists['fastsurfer'][:2] == [('sub-1', 'sub-1_7T', 'ses-1,ses-2', '0.75'), ('sub-1', 'sub-1_3T', 'ses-3', '1.00')]
    assert [len(lists[name]) for name in ('sessions', 'glm', 'glm-held')] == [5, 3, 1]
    assert lists['problems'] == [('sub-3', 'ses-1', '2 T1w images, 1 runs'), ('sub-4', 'ses-1', 'no events')]


def test_glm(tmp):
    """Finds the run's files and TR, and activation from events that are 4 s late."""
    regression = importlib.import_module('run-regression')
    parts = ('left_arm', 'left_foot', 'left_hand', 'lips', 'right_arm', 'right_foot', 'right_hand')
    tr, run, rng = 1.1, '_dir-AP_run-1_part-mag', np.random.default_rng(0)
    events = pd.DataFrame({'onset': 10 + np.arange(28) * 11., 'duration': 9.9, 'trial_type': parts * 4})
    design = make_first_level_design_matrix(np.arange(300) * tr, events, hrf_model='spm', drift_model=None)
    data = 100 + rng.normal(size=(6, 6, 6, 300))
    data[2, 3, 2] += 5 * design['right_hand'].to_numpy()
    name = f'sub-1/ses-1/func/sub-1_ses-1_task-bodyloc{run}'
    image(tmp / f'fmriprep/{name}_{SPACE}_desc-preproc_bold', data, {'RepetitionTime': tr})
    image(tmp / f'fmriprep/{name}_{SPACE}_desc-brain_mask', np.ones((6, 6, 6)), {})
    noise = [f'{kind}_{axis}' for kind in ('trans', 'rot') for axis in 'xyz'] + [f'{t}_comp_cor_{i:02d}' for t in 'cw' for i in range(5)]
    pd.DataFrame(rng.normal(size=(300, 16)), columns=noise).to_csv(tmp / f'fmriprep/{name}_desc-confounds_timeseries.tsv', sep='\t')
    events_path = tmp / f'bids/{name}_events.tsv'.replace('_part-mag', '')
    write(events_path, events.assign(onset=events['onset'] + 4).to_csv(sep='\t', index=False) + '0\t7.2\trest_deadTRs\n')

    os.environ.update(TMP_DATA_DIR=f'{tmp}/bids', FMRIPREP_DIR=f'{tmp}/fmriprep', TMP_OUTPUT_DIR=f'{tmp}/glm')
    config = {**regression.load_config(HERE / 'regress_config_nomask.json'), 'n_jobs': 1, 'smoothing_fwhm': None}
    assert regression.find_runs(config, 'sub-1', 'ses-1') == [run]
    peak = {}
    for shift in (0, -4):
        regression.run_glm(config, 'sub-1', 'ses-1', run, events_shift=shift)
        out = f'{tmp}/glm/{name}_{SPACE}_desc-z_score-unmasked_stats'
        saved = json.loads(Path(f'{out}.json').read_text())
        assert (saved['config']['TR'], saved['config']['events_shift']) == (tr, shift)
        z = nib.load(f'{out}.nii.gz').get_fdata()[..., saved['volume_labels'].index('RHvsOthers')]
        assert np.unravel_index(z.argmax(), z.shape) == (2, 3, 2)
        peak[shift] = z.max()
    assert peak[-4] > peak[0]

    # The names in the 3T events files give the same result.
    events_path.write_text(events_path.read_text().replace('_arm', '_elbow').replace('lips', 'tongue'))
    regression.run_glm(config, 'sub-1', 'ses-1', run, events_shift=-4)
    assert (nib.load(f'{out}.nii.gz').get_fdata()[..., saved['volume_labels'].index('RHvsOthers')] == z).all()
    assert len(json.loads(Path(f'{out}.json').read_text())['config']['renamed_events']) == 3


def test_sensitivity(tmp):
    """Recovers a 4 mm offset between arms, and none between identical ones."""
    sensitivity = importlib.import_module('sdc-sensitivity')
    gm = np.zeros((40, 20, 20))
    gm[:, 8:10] = 1
    for i in range(1, 7):
        name = f'sub-{i}_ses-1'
        write(tmp / f'bids/sub-{i}/ses-1/func/{name}_task-bodyloc_run-1_bold.json', {'MagneticFieldStrength': 6.98 if i < 6 else 2.89})
        for arm, offset in (('', 1), ('-syn-rep', 1), ('-fmap', 0)):
            z = np.random.default_rng(i).normal(scale=.1, size=(40, 20, 20, 7))
            for x in (10, 29):
                z[x - 2:x + 3, 8 + offset:10 + offset, 8:13] += 6
            image(tmp / f'derivatives/nilearn{arm}/output/sub-{i}/ses-1/func/{name}_task-bodyloc_run-1_{SPACE}_desc-z_score-unmasked_stats',
                  z, {'volume_labels': sensitivity.CONTRASTS})
            image(tmp / f'derivatives/fmriprep{arm}/output/sub-{i}/ses-1/anat/{name}_{SPACE}_label-GM_probseg', gm, {})
    sessions = [(f'sub-{i}', 'ses-1') for i in range(1, 7)]
    table = sensitivity.summarise(sensitivity.compare(tmp, sessions, ['syn', 'fmap'])).set_index(['field (T)', 'measure'])
    assert list(table['n (people)']) == [1, 1, 1, 5, 5, 5]
    assert abs(table.loc[(7, 'y_shift'), 'mean'] + 4) < .1 and table.loc[(7, 'gm'), 'CI low'] > .4
    assert not sensitivity.compare(tmp, sessions, ['syn', 'syn-rep'])[['gm', 'y_shift', 'shift']].any(axis=None)


def test_callosum(tmp):
    """Only the callosum outside the mask goes, and any other label there is still counted."""
    seg = np.zeros((9, 9, 9), np.uint8)
    seg[2:6, 2:6, 2:6] = 2
    mask = (seg > 0).astype(np.uint8)
    seg[3, 3, 3:8] = 251  # two of the five are outside

    for other in (0, 3):
        seg[8, 8, :other] = 41
        for name, data in (('seg', seg), ('mask', mask)):
            nib.save(nib.MGHImage(data, np.eye(4)), tmp / f'{name}.mgz')
        said = subprocess.check_output([sys.executable, HERE / 'count-outside-mask.py', tmp / 'seg.mgz', tmp / 'mask.mgz'], text=True)
        assert int(said) == other, said
        assert (np.asanyarray(nib.load(tmp / 'seg.mgz').dataobj) == np.where((seg == 251) & (mask == 0), 0, seg)).all()


STUBS = {
    'nproc': 'echo 1',
    'module': 'echo fmriprep/25.2.8',
    'singularity': '''
        echo "$@" > "$TMP/log"; [[ -z "${BROKEN:-}" ]] || exit 0
        surf="$TMP/derivatives/long-fastsurfer/output/sub-1_ses-1/surf"; mkdir -p "$surf"
        for s in white pial inflated sphere.reg thickness sulc curv; do echo x | tee "$surf/lh.$s" > "$surf/rh.$s"; done''',
    # Reports the correction its options ask for and a good fit to the T1w, or no correction and a bad fit if BROKEN.
    # If the head MOVED, the fit is only good from fMRIPrep's own start. PART goes into every name, apart from the transform's.
    'fmriprep': '''
        echo "$@" > "$TMP/log"; out="${@: -2:1}/sub-1"; run=sub-1_ses-1_task-bodyloc_run-1${PART:-}
        case "$*" in *syn-sdc*) m=FLB;; *"ignore fieldmaps"*) m=None;; *) m=PEB/PEPOLAR;; esac
        cost=0.2; [[ -z "${BROKEN:-}" ]] || { m=None; cost=0.8; }
        [[ -z "${MOVED:-}" || "$*" == *"--bold2anat-init auto"* ]] || cost=0.75
        mkdir -p "$out/ses-1/func" "$out/figures"
        for f in space-MNI152NLin2009cAsym_desc-{preproc_bold,brain_mask}.nii.gz desc-confounds_timeseries.tsv; do
            echo x > "$out/ses-1/func/${run}_$f"; done
        echo "{\\"FinalCost\\": $cost, \\"Sources\\": []}" > "$out/ses-1/func/${run%_part-mag}_from-boldref_to-T1w_mode-image_desc-coreg_xfm.json"
        echo "distortion correction: $m" > "$out/figures/${run}_desc-summary_bold.html"''',
}


def test_array(tmp):
    """The array script against stand-ins for FastSurfer and fMRIPrep."""
    add_session(tmp / 'bids', 'sub-1', 'ses-1', t1ws=['_rec-B1corr'])
    write(tmp / 'fastsurfer.tsv', 'sub-1\tsub-1_7T\tses-1\t0.75\n')
    for stage in ('fmriprep', 'glm'):
        write(tmp / f'{stage}.tsv', 'sub-1\tses-1\n')
    for name, body in STUBS.items():
        write(tmp / 'bin' / name, f'#!/bin/bash\n{body}\n')
        (tmp / 'bin' / name).chmod(0o755)

    def run(stage, *arm, **env):
        write(tmp / 'log')
        result = subprocess.run(
            ['bash', HERE / 'array.sbatch', stage, tmp, tmp / f'{stage}.tsv', *arm], cwd=HERE, text=True, capture_output=True,
            env={'PATH': f'{tmp}/bin:{os.environ["PATH"]}', 'TMP': str(tmp), 'SLURM_ARRAY_TASK_ID': '1', **env})
        return result.returncode, result.stdout + result.stderr, (tmp / 'log').read_text()

    # A program that exits 0 without its output must not pass.
    code, text, _ = run('fastsurfer', BROKEN='1')
    assert code == 1 and 'ses-1 lh.white' in text, text
    code, text, log = run('fastsurfer')
    assert code == 0 and '/data/sub-1/ses-1/anat/sub-1_ses-1_rec-B1corr_T1w.nii.gz' in log and '--vox_size 0.75' in log, (text, log)
    assert f'-B {HERE}/count-outside-mask.py:/fastsurfer/recon_surf/count_outside_mask.py' in log, log
    assert run('fastsurfer')[::2] == (0, '')  # already complete
    # Nor may SyN that fell back to no correction, or a BOLD in the wrong place, and the GLM must not use them.
    code, text, _ = run('fmriprep', BROKEN='1')
    assert code == 1 and "does not say 'distortion correction: FLB'" in text and 'cost 0.8' in text, text
    code, text, _ = run('glm', PYTHON='true')
    assert code == 1 and 'fMRIPrep has to finish' in text and 'cost 0.8' in text, text
    for arm, options in (('syn', '--ignore fieldmaps slicetiming --use-syn-sdc warn --force bbr syn-sdc'),
                         ('syn-rep', '--ignore fieldmaps slicetiming --use-syn-sdc warn --force bbr syn-sdc'),
                         ('fmap', '--ignore slicetiming --force bbr --output'),
                         ('none', '--ignore fieldmaps slicetiming --force bbr --output')):
        code, text, log = run('fmriprep', arm)
        assert code == 0 and options in log and log.count('--force') == 1, (text, log)
        assert '--return-all-components' in log and '--bold2anat-init header' in log, log
        assert (tmp / 'derivatives' / ('fmriprep' if arm == 'syn' else f'fmriprep-{arm}')).is_dir()
    assert run('fmriprep', 'topup')[0] == 1
    # A head that moved too far for the scanner coordinates gets a second run, and only then.
    code, text, log = run('fmriprep', 'syn-moved', MOVED='1')
    assert code == 0 and 'cost 0.75' in text and '--bold2anat-init auto' in log, (text, log)
    code, text, _ = run('glm', PYTHON='true')  # now fMRIPrep has finished, but this GLM leaves no maps
    assert code == 1 and 'fMRIPrep has to finish' not in text and 'desc-z_score-unmasked_stats' in text, text
    # Magnitude and phase images.
    for path in (tmp / 'bids/sub-1/ses-1/func').iterdir():
        path.unlink()
    add_session(tmp / 'bids', 'sub-1', 'ses-1', run='_run-1_part-mag', t1ws=())
    code, text, _ = run('fmriprep', 'syn-part', PART='_part-mag')
    assert code == 0, text


if __name__ == '__main__':
    for test in (test_job_lists, test_glm, test_sensitivity, test_callosum, test_array):
        with tempfile.TemporaryDirectory() as folder:
            test(Path(folder))
        print(f'ok  {test.__name__}')
