"""
Write the lists for `array.sbatch` from a BIDS folder, and print their
lengths:

    fastsurfer.tsv  subject, template name, comma-separated sessions,
                    smallest voxel size (one line per field strength)
    sessions.tsv    subject, session
    sdc.tsv         sessions with an opposite phase-encode scan
    glm.tsv         sessions with events
    glm-held.tsv    sessions with `rest_deadTRs` events, whose timing has
                    to be checked first
    problems.tsv    subject, session, problem

Usage: python make-job-lists.py <BIDS folder> <output folder>
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import nibabel as nib

NAMES = ('fastsurfer', 'sessions', 'sdc', 'glm', 'glm-held', 'problems')


def sidecar(image):
    return json.loads(Path(str(image).replace('.nii.gz', '.json')).read_text())


def has_opposite_scan(folder, bold):
    """Whether an EPI in fmap/ is meant for the run and has the opposite phase encoding."""
    direction = sidecar(bold)['PhaseEncodingDirection']
    opposite = direction[0] if direction.endswith('-') else direction + '-'
    return any(meta['PhaseEncodingDirection'] == opposite and bold.name in str(meta.get('IntendedFor'))
               for meta in map(sidecar, folder.glob('fmap/*_epi.nii.gz')))


def make_lists(bids):
    lists = {name: [] for name in NAMES}
    groups = defaultdict(list)
    for folder in sorted(Path(bids).glob('sub-*/ses-*')):
        session = folder.parent.name, folder.name
        t1ws = list(folder.glob('anat/*T1w.nii.gz'))
        bolds = [b for b in folder.glob('func/*_task-bodyloc*_bold.nii.gz') if '_part-phase' not in b.name]
        if len(t1ws) != 1 or not bolds:
            lists['problems'].append((*session, f'{len(t1ws)} T1w images, {len(bolds)} runs'))
            continue
        lists['sessions'].append(session)
        field = round(sidecar(t1ws[0])['MagneticFieldStrength'])
        groups[session[0], f'{session[0]}_{field}T'].append((session[1], min(nib.load(t1ws[0]).header.get_zooms())))
        if all(has_opposite_scan(folder, bold) for bold in bolds):
            lists['sdc'].append(session)

        events = [Path(str(b).replace('_part-mag', '').replace('_bold.nii.gz', '_events.tsv')) for b in bolds]
        if not all(path.exists() for path in events):
            lists['problems'].append((*session, 'no events'))
        elif any('rest_deadTRs' in path.read_text() for path in events):
            lists['glm-held'].append(session)
        else:
            lists['glm'].append(session)
    lists['fastsurfer'] = [(sub, template, ','.join(ses for ses, _ in group), f'{min(1, *(size for _, size in group)):.2f}')
                           for (sub, template), group in groups.items()]
    return lists


if __name__ == '__main__':
    output = Path(sys.argv[2])
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in make_lists(sys.argv[1]).items():
        (output / f'{name}.tsv').write_text(''.join('\t'.join(row) + '\n' for row in rows))
        print(f'{len(rows):4d}  {name}.tsv')
