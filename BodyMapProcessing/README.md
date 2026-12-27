# BodyMapProcessing

Processing code for the body localiser fMRI (`task-bodyloc`), whose stimulus script is in
`BehaviouralTasks/BodyLocaliser/`. The scripts read BIDS data and write derivatives. Most shell
scripts take `--sub` and `--session`, and `--dry-run` prints the commands without running them.

## preprocessing/

Surface reconstruction, fMRIPrep and first-level model:

| Script | What it does |
|---|---|
| `run-long-fastsurfer.sh` | Longitudinal FastSurfer reconstruction across a subject's sessions |
| `count-outside-mask.py` | Replaces `count_outside_mask.py` of FastSurfer 2.6.1, and first removes corpus callosum labels outside the brain mask. `run-long-fastsurfer.sh` mounts it into the container |
| `run-fastsurfer.sh` | Single-session FastSurfer reconstruction |
| `run-fmriprep.sh` | fMRIPrep with the FastSurfer output as its FreeSurfer subjects directory, output in MNI152NLin2009cAsym. BOLD-to-T1w registration starts from the scanner coordinates (`--bold2anat-init header`). `--sdc` sets the distortion correction: `syn` (default, fieldmap-less), `fmap` (reverse phase-encode scans) or `none`. Arguments after `--` go to fMRIPrep |
| `run-regression.py` | First-level GLM in nilearn on the fMRIPrep output; contrasts, motion censoring, smoothing and masking are set in `regress_config_mask.json` or `regress_config_nomask.json`, which read the folders from `TMP_DATA_DIR` (BIDS), `FMRIPREP_DIR` and `TMP_OUTPUT_DIR` |
| `atlas.py` | Adds Glasser 2016 and HMAT 2006 atlas fetchers to `nilearn.datasets`; imported by `run-regression.py` |

Running a whole dataset on a Slurm cluster:

| Script | What it does |
|---|---|
| `make-job-lists.py` | Writes the lists of subjects and sessions for each stage, and the sessions with a problem |
| `array.sbatch` | Runs one stage (`fastsurfer`, `fmriprep` or `glm`) for one line of a list, and skips finished work. Fails if an output is missing, if the fMRIPrep report does not name the requested distortion correction, or if the `bbregister` cost is 0.55 or more, after a second `fmriprep` run with `--bold2anat-init auto`. `glm` requires a session that passed `fmriprep` |
| `sdc-sensitivity.py` | Compares two distortion corrections in the sessions with a reverse phase-encode scan |
| `test_preprocessing.py` | Checks these scripts on synthetic data |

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

### Running a whole dataset

`PROJECT` holds `bids/` (the dataset) and `fastsurfer/` (`fastsurfer-latest.sif` and the FreeSurfer
`license.txt`). Outputs go to `PROJECT/derivatives/`. Submit from inside `preprocessing/`.
`RESOURCES` is the account, partition, CPUs, memory and time.

```bash
python test_preprocessing.py
python make-job-lists.py PROJECT/bids PROJECT/lists

sbatch --array=1-$(wc -l < PROJECT/lists/fastsurfer.tsv) RESOURCES array.sbatch fastsurfer PROJECT PROJECT/lists/fastsurfer.tsv
sbatch --array=1-$(wc -l < PROJECT/lists/sessions.tsv) RESOURCES array.sbatch fmriprep PROJECT PROJECT/lists/sessions.tsv
sbatch --array=1-$(wc -l < PROJECT/lists/glm.tsv) RESOURCES array.sbatch glm PROJECT PROJECT/lists/glm.tsv
```

Submit each stage when the one before it has finished. Run one `fmriprep` session before the rest: it copies `fsaverage` into the FastSurfer output folder.

`glm-held.tsv` lists the sessions with `rest_deadTRs` events. `EVENTS_SHIFT` (seconds) is added
to every event onset in the `glm` stage.

To compare two distortion corrections, run `fmriprep` and `glm` on `sdc.tsv` with each of them as the last
argument (`syn`, `fmap` or `none`), then:

```bash
python sdc-sensitivity.py PROJECT PROJECT/lists/sdc.tsv PROJECT/syn-fmap.csv syn fmap
```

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
