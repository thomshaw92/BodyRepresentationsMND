#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#
# Run one stage for one line of a list from make-job-lists.py. Submit it from
# this folder, with the resources on the command line:
#
#   sbatch --array=1-N RESOURCES array.sbatch STAGE PROJECT LIST [ARM]
#
# STAGE    fastsurfer, fmriprep or glm
# PROJECT  absolute path of the folder with bids/ and fastsurfer/ (the container
#          fastsurfer-latest.sif and license.txt)
# ARM      distortion correction: syn (default), fmap or none. Anything after a
#          hyphen only names the output, so syn-rep repeats syn.
#
# The GLM uses PYTHON, and adds EVENTS_SHIFT seconds to every onset, if set.
# Finished work is skipped. A task fails unless every expected output is there,
# whatever the program's exit code.
set -uo pipefail

STAGE="$1"
PROJECT="$2"
LIST="$3"
ARM="${4:-syn}"
CODE="${SLURM_SUBMIT_DIR:-$PWD}"
CPUS="${SLURM_CPUS_PER_TASK:-1}"

fail() { echo "FAILED: $*" >&2; exit 1; }

BIDS="$PROJECT/bids"
DERIV="$PROJECT/derivatives"
FS_DIR="$DERIV/long-fastsurfer/output"
SUFFIX=""
[[ "$ARM" == syn ]] || SUFFIX="-$ARM"
FMRIPREP_DIR="$DERIV/fmriprep$SUFFIX/output"
GLM_DIR="$DERIV/nilearn$SUFFIX/output"

[[ -x "$CODE/run-fmriprep.sh" ]] || fail "submit this from the folder it is in"
[[ -d "$BIDS" ]] || fail "no BIDS folder at $BIDS"
IFS=$'\t' read -r SUB FIELD2 FIELD3 FIELD4 < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "${SUB:-}" ]] || fail "line $SLURM_ARRAY_TASK_ID of $LIST is empty"

# Each missing_ function prints the outputs that are not there.

missing_fastsurfer() {
    local ses hemi surf
    for ses in ${FIELD3//,/ }; do
        for hemi in lh rh; do
            for surf in white pial inflated sphere.reg thickness sulc curv; do
                [[ -s "$FS_DIR/${SUB}_$ses/surf/$hemi.$surf" ]] || echo "$ses $hemi.$surf"
            done
        done
    done
}

# Names of the session's runs, up to the suffix, as fMRIPrep writes them.
runs() {
    local bold
    for bold in "$BIDS/$SUB/$SES/func/${SUB}_${SES}"_task-bodyloc*_bold.nii.gz; do
        [[ -e "$bold" && "$bold" != *_part-phase* ]] || continue
        basename "$bold" _bold.nii.gz
    done
}

missing_fmriprep() {
    local run file method cost
    case "${ARM%%-*}" in
        syn)  method='FLB' ;;
        fmap) method='PEB/PEPOLAR' ;;
        none) method='None' ;;
        *) echo "unknown arm $ARM"; return ;;
    esac
    [[ -n "$(runs)" ]] || echo "no BOLD run in $SUB $SES"
    for run in $(runs); do
        for file in space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz \
                    space-MNI152NLin2009cAsym_desc-brain_mask.nii.gz \
                    desc-confounds_timeseries.tsv; do
            [[ -s "$FMRIPREP_DIR/$SUB/$SES/func/${run}_$file" ]] || echo "${run}_$file"
        done
        # fMRIPrep carries on without a correction it could not make, and says so
        # only in the report.
        grep -qs "distortion correction: $method" "$FMRIPREP_DIR/$SUB"/{,"$SES"/}figures/"${run}_desc-summary_bold.html" ||
            echo "$run: the report does not say 'distortion correction: $method'"
        # bbregister's cost says how well the BOLD fits the cortex: 0 is perfect, 1 is
        # no match. fMRIPrep leaves _part-mag out of the names of the transforms.
        cost="$(sed -n 's/.*"FinalCost": *\([0-9.]*\).*/\1/p' \
            "$FMRIPREP_DIR/$SUB/$SES/func/${run/_part-mag/}_from-boldref_to-T1w"*_xfm.json 2>/dev/null)"
        awk -v cost="${cost:-1}" 'BEGIN { exit !(cost < 0.55) }' ||
            echo "$run: the BOLD may be in the wrong place on the T1w (bbregister cost ${cost:-not found}, limit 0.55)"
    done
}

missing_glm() {
    local run stat
    [[ -n "$(runs)" ]] || echo "no BOLD run in $SUB $SES"
    for run in $(runs); do
        for stat in stat z_score p_value z_score_fdr_q001 betas betas_var; do
            stat="${run}_space-MNI152NLin2009cAsym_desc-$stat-unmasked_stats.nii.gz"
            [[ -s "$GLM_DIR/$SUB/$SES/func/$stat" ]] || echo "$stat"
        done
    done
}

if [[ "$STAGE" != fastsurfer ]]; then
    SES="$FIELD2"
    [[ -n "$SES" ]] || fail "no session on line $SLURM_ARRAY_TASK_ID of $LIST"
fi
case "$STAGE" in fastsurfer|fmriprep|glm) ;; *) fail "unknown stage $STAGE" ;; esac

if [[ "$STAGE" == glm ]]; then
    MISSING="$(missing_fmriprep)"
    [[ -z "$MISSING" ]] || fail "fMRIPrep has to finish this session first:"$'\n'"$MISSING"
fi

if [[ -z "$("missing_$STAGE")" ]]; then
    echo "Already complete: $STAGE $ARM, line $SLURM_ARRAY_TASK_ID"
    exit 0
fi

SECONDS=0
case "$STAGE" in
    fastsurfer)
        "$CODE/run-long-fastsurfer.sh" --sub "$SUB" --sessions "$FIELD3" --tid "$FIELD2" \
            --data-dir "$BIDS" --fast-dir "$PROJECT/fastsurfer" --output-dir "$FS_DIR" --n-threads "$CPUS" \
            -- --vox_size "$FIELD4"  # The template step needs one size for all sessions.
        ;;
    fmriprep)
        WORK="$PROJECT/work/fmriprep-$ARM/${SUB}_$SES"
        PREP=( "$CODE/run-fmriprep.sh" --sub "$SUB" --session "$SES" --sdc "${ARM%%-*}"
            --data-dir "$BIDS" --fs-dir "$FS_DIR" --output-dir "$FMRIPREP_DIR" --work-dir "$WORK"
            --fs-license "$PROJECT/fastsurfer/license.txt" --n-threads "$CPUS" )
        "${PREP[@]}"
        ;;
    glm)
        TMP_DATA_DIR="$BIDS" FMRIPREP_DIR="$FMRIPREP_DIR" TMP_OUTPUT_DIR="$GLM_DIR" \
            "${PYTHON:-python}" "$CODE/run-regression.py" -c "$CODE/regress_config_nomask.json" \
            --sub "$SUB" --ses "$SES" --events-shift "${EVENTS_SHIFT:-0}"
        ;;
esac
STATUS=$?

MISSING="$("missing_$STAGE")"
# If the head moved a lot after the T1w, the scanner coordinates are too far off.
if [[ "$STAGE" == fmriprep && $STATUS -eq 0 && "$MISSING" == *"wrong place"* ]]; then
    echo "$MISSING"
    echo "Trying again with fMRIPrep's own start"
    "${PREP[@]}" -- --bold2anat-init auto
    STATUS=$?
    MISSING="$(missing_fmriprep)"
fi
[[ -z "$MISSING" ]] || fail "exit code $STATUS, and these outputs are missing:"$'\n'"$MISSING"
[[ $STATUS -eq 0 ]] || fail "every output is there but the exit code is $STATUS"

# The working files are only needed to resume a failed run.
[[ "$STAGE" != fmriprep ]] || rm -rf "$WORK"
echo "Complete: $STAGE $ARM, line $SLURM_ARRAY_TASK_ID, $SECONDS s"
