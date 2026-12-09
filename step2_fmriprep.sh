#!/bin/bash
# Step 2: preprocess one participant with fMRIPrep 22.0.1.
#
# Usage:   bash step2_fmriprep.sh <subjectID>        (e.g. bash step2_fmriprep.sh 154)
# Set first (absolute paths):
#   FMRIPREP_IMG  Apptainer/Singularity image of nipreps/fmriprep:22.0.1
#                 (apptainer build fmriprep-22.0.1.simg docker://nipreps/fmriprep:22.0.1)
#   FS_LICENSE    FreeSurfer license file (license.txt)
#   NTHREADS      CPUs for fMRIPrep (8, with 32 GB of memory, works well)
# Uses the `singularity` command, which Apptainer also provides.
#
# Input:   data/bids/ (raw BIDS from OSF; fMRIPrep averages the two sessions' T1w images into one anatomical template)
# Output:  data/derivatives/fmriprep/sub-<id>/ (BOLD in MNI152NLin2009cAsym, confounds, brain masks,
#          reports) and data/derivatives/freesurfer/sub-<id>/ (FreeSurfer, in its own folder per participant
#          so that participants can run in parallel). fMRIPrep's scratch folder,
#          data/derivatives/fmriprep_work/sub-<id>/, is deleted when the run succeeds.
# Paper:   Methods, fMRI preprocessing.
set -euo pipefail

sub=$1
: "${FMRIPREP_IMG:?set FMRIPREP_IMG to the fMRIPrep 22.0.1 image}"
: "${FS_LICENSE:?set FS_LICENSE to a FreeSurfer license file}"
: "${NTHREADS:?set NTHREADS to the number of CPUs fMRIPrep may use}"
repo=$(cd "$(dirname "$0")" && pwd)
data=$(cd "$repo/data" && pwd -P)   # data/ may be a symlink to scratch space; the container needs the real path
# fMRIPrep 22.0.1's FreeSurfer surface step aborts on file paths over 214 characters, which this folder layout
# reaches when the real path of data/ is longer than 42 characters.
if [ ${#data} -gt 42 ]; then
    echo "The real path of data/ ($data) has ${#data} characters; fMRIPrep needs 42 or fewer." >&2
    echo "Make data/ a symlink to a shorter folder." >&2
    exit 1
fi
mkdir -p "$data/derivatives/freesurfer/sub-$sub"

# --dummy-scans 5 tells fMRIPrep that the first 5 volumes are not at steady state; they stay in its
# outputs, and the GLMs drop them. TEMPLATEFLOW_HOME points fMRIPrep to the templates inside the image.
singularity run --cleanenv -B "$data" -B "$FS_LICENSE" \
    --env TEMPLATEFLOW_HOME=/home/fmriprep/.cache/templateflow "$FMRIPREP_IMG" \
    "$data/bids" "$data/derivatives/fmriprep" participant \
    --participant-label "$sub" \
    --fs-license-file "$FS_LICENSE" \
    --fs-subjects-dir "$data/derivatives/freesurfer/sub-$sub" \
    --dummy-scans 5 \
    --stop-on-first-crash \
    --nprocs "$NTHREADS" \
    -w "$data/derivatives/fmriprep_work/sub-$sub"

rm -rf "$data/derivatives/fmriprep_work/sub-$sub"
