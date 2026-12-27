#!/bin/bash

# Parse arguments.
PARSED=$(getopt --options "" --long sub:,sess:,session:,data-dir:,fs-dir:,output-dir:,dry-run,n-threads:,fmriprep-version:,fs-license:,sdc:,work-dir: --name "$0" -- "$@")
# Terminate script if failed to parse arguments properly.
if [[ $? -ne 0 ]]; then
    echo "Error parsing options" >&2
    exit 1
fi

# Reset the positional parameters to the parsed arguments.
eval set -- "$PARSED"

SUB=""
SESSION=""
DATA_DIR="."
OUTPUT_DIR=""
DRYRUN=false
# A bug was introduced in 25.1.0 that stretched data out of FoV of EPI. It was
# fixed in 25.2.0. Be careful when using any version between those two.
# Versions before 25.2.8 put the BOLD in the wrong place if FreeSurfer's T1 is
# not exactly on the session's T1w, as after longitudinal FastSurfer
# (https://github.com/nipreps/fmriprep/pull/3731).
FMRIPREP_VERSION="25.2.8"
# Use the max amount of available threads as the default value.
NTHREADS=`nproc`
FS_LICENSE_FILE="./license.txt"
FS_DIR=""
WORK_DIR=""
# Susceptibility distortion correction:
#   syn:  fieldmap-less (SyN) in every session, ignoring any fieldmaps.
#   fmap: from the reverse phase-encode scans in fmap/. Fails to correct
#         sessions without them.
#   none: no correction.
SDC="syn"

# Extract values from arguments. `--` indicates the end of arguments.
while true; do
    case "$1" in
        --sub)
            SUB="$2"
            shift 2
            ;;
        --session|--sess)
            SESSION="$2"
            shift 2
            ;;
        --data-dir)
            DATA_DIR="$2"
            shift 2
            ;;
        --fs-dir)
            FS_DIR="$2"
            shift 2
            ;;
		--output-dir)
			OUTPUT_DIR="$2"
			shift 2
			;;
        --sdc)
            SDC="$2"
            shift 2
            ;;
        --work-dir)
            WORK_DIR="$2"
            shift 2
            ;;
        --dry-run)
            DRYRUN=true
            shift
            ;;
        --n-threads)
            NTHREADS="$2"
            shift 2
            ;;
		--fmriprep-version)
			FMRIPREP_VERSION="$2"
			shift 2
			;;
		--fs-license)
			FS_LICENSE_FILE="$2"
			shift 2
			;;
        --)
            shift
            break
            ;;
        *)
            echo "Unexpected option: $1"
            exit 1
            ;;
    esac
done

# Make sure to use the DATA_DIR value that was sepcified in the arguments.
if [[ -z "$FS_DIR" ]]; then
    FS_DIR="${DATA_DIR}/derivatives/long-fastsurfer/output"
fi
if [[ -z "$OUTPUT_DIR" ]]; then
    OUTPUT_DIR="${DATA_DIR}/derivatives/fmriprep/output"
fi

# Check that required arguments are present. If not terminate the script.
if [[ -z "$SUB" || -z "$SESSION" ]]; then
    echo "Error: Both --sub and --sess/--session are required"
    exit 1
fi
if [[ -z "$WORK_DIR" ]]; then
    WORK_DIR="$OUTPUT_DIR/$SUB/$SESSION/wrk-dir"
fi

# fMRIPrep keeps only the last of repeated --ignore or --force options, so each
# is given once with all of its values.
case "$SDC" in
    syn)  SDC_ARGS=( --ignore fieldmaps slicetiming --use-syn-sdc warn --force bbr syn-sdc ) ;;
    fmap) SDC_ARGS=( --ignore slicetiming --force bbr ) ;;
    none) SDC_ARGS=( --ignore fieldmaps slicetiming --force bbr ) ;;
    *)
        echo "Error: --sdc must be syn, fmap or none, not $SDC"
        exit 1
        ;;
esac

# The GLM uses five CSF and five WM components. By default fMRIPrep saves only as
# many as explain half of the variance, which can be fewer than five.
# The BOLD is placed on the T1w from the scanner coordinates. By default fMRIPrep
# starts with the centre of one on the centre of the other, which can be too far
# off for a BOLD that covers only part of the head.
# FMRIPREP does not like 'sub-' and 'ses-' prefixes.
fmriprep_cmd=(
    fmriprep --skip_bids_validation
             --participant-label "${SUB#sub-}"
             --session-label "${SESSION#ses-}"
             --subject-anatomical-reference unbiased
             "${SDC_ARGS[@]}"
             --output-spaces MNI152NLin2009cAsym
             --medial-surface-nan
             --skull-strip-fixed-seed
             --skull-strip-template OASIS30ANTs
             --random-seed 12345
             --bold2anat-init header
             --bold2anat-dof 12
             --return-all-components
             --fs-license-file "$FS_LICENSE_FILE"
             -w "$WORK_DIR"
             --write-graph
             --notrack
             --aggregate-session-reports 1
             --fs-subjects-dir "$FS_DIR"
             --fs-no-resume
             --nthreads "$NTHREADS"
             "$@"
             "$DATA_DIR"
             "$OUTPUT_DIR"
             participant
)

if [ "$DRYRUN" = true ]; then
    echo "${fmriprep_cmd[@]}"
    exit 0
fi

MODULES=( "fmriprep/$FMRIPREP_VERSION" )
for mod in "${MODULES[@]}"; do
    # Provide a better error message if the module does not exist.
    if ! module avail $mod 2>&1 | grep -q "$mod"; then
        echo "Module ${mod} could not be found. Make sure that it is downloaded
    and that you used 'module use <path/to/neurodesk/containers>' before running
    this."
        exit 1
    fi
    module load $mod
done

# This env variable overwrites whatever is passed as `fs-subjects-dir` below.
# Setting it to an empty string then uses the argument value below.
export SINGULARITYENV_SUBJECTS_DIR=""
export APPTAINERENV_SUBJECTS_DIR=""

mkdir -p "$OUTPUT_DIR" "$WORK_DIR"
"${fmriprep_cmd[@]}"
