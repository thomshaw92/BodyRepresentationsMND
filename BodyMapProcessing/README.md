# BodyMapProcessing

Processing code for the body localiser fMRI (`task-bodyloc`), whose stimulus script is in
`BehaviouralTasks/BodyLocaliser/`. The scripts read BIDS data and write derivatives. Most shell
scripts take `--sub` and `--session`, and `--dry-run` prints the commands without running them.

## preprocessing/

Surface reconstruction, fMRIPrep and first-level model:

| Script | What it does |
|---|---|
| `run-long-fastsurfer.sh` | Longitudinal FastSurfer reconstruction across a subject's sessions |
| `run-fastsurfer.sh` | Single-session FastSurfer reconstruction |
| `run-fmriprep.sh` | fMRIPrep with the FastSurfer output as its FreeSurfer subjects directory, output in MNI152NLin2009cAsym |
| `run-regression.py` | First-level GLM in nilearn on the fMRIPrep output; contrasts, motion censoring, smoothing and masking are set in `regress_config_mask.json` or `regress_config_nomask.json` |
| `atlas.py` | Adds Glasser 2016 and HMAT 2006 atlas fetchers to `nilearn.datasets`; imported by `run-regression.py` |

FreeSurfer `recon-all-clinical` and AFNI:

| Script | What it does |
|---|---|
| `recon-all-clinical-master.sh` | Runs the three scripts below for every subject and session; run it from inside `preprocessing/` |
| `run-recon-all-clinical.sh` | FreeSurfer `recon-all-clinical` |
| `run-suma.sh` | SUMA surface files plus white matter and CSF masks from the FreeSurfer segmentation |
| `cleanup.sh` | Zips a session's output into `contents.zip` and keeps only the files in a keep list such as `bodymap-keep-files.txt` |
| `repack.sh` | Restores selected files from `contents.zip` |
| `run-afni-pipeline.sh` | `afni_proc.py` preprocessing |
| `run-ants-registration.sh` | ANTs SyN registration to the MNI template |
| `extract-mni-template.sh` | Extracts that MNI template from the AFNI atlas distribution |

## analyses/

Analyses of the first-level maps from `preprocessing/`: body maps for each session, and group
statistics. Install the Python packages with `pip install -r analyses/requirements.txt`.

| Path | What it does |
|---|---|
| `bodymaps/bodymap-runner.py` | Runs the per-session body map pipeline set out in a YAML config as Pydra tasks, caching each step. Run it as `python bodymap-runner.py --sub sub-01 --ses ses-01 --base-dir <derivatives folder>` |
| `bodymaps/config.yaml` | The body map pipeline: FDR correction, thresholding, ROIs, winner-take-all and largest components, then projection to the MNI and fsaverage surfaces and plots on pial and inflated meshes |
| `bodymaps/config-deactivation.yaml` | The same pipeline on inverted z and p maps, for deactivation |
| `utils/volume.py`, `utils/surface.py`, `utils/plotting.py` | The functions the configs call; `utils/_common.py` sets out their conventions |
| `utils/provenance.py` | Writes a JSON sidecar next to every output, recording its inputs, settings and the git commit |
| `utils/io_utils.py` | File naming and saving |
| `utils/parser.py` | `AggregateData`: loads and validates an MRI aggregate spreadsheet (one row per scan session, keyed on `MND.ID` and `MND.IMAGING.session`), filters it, summarises it and runs group tests |
| `voxel-lme/fit.py` | Fits a linear mixed-effects model with pymer4 at the given voxels: `python fit.py -c config.json -i x y z [-i x y z ...] -o name`. The JSON config sets `data_file`, `voxel_file`, `query`, `formula` and `output_prefix` |
| `voxel-lme/pymer4-container.def` | Singularity definition of the container that `fit.py` runs in |
