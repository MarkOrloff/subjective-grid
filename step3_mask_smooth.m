function step3_mask_smooth(subjectID)
% Step 3: brain-mask and smooth one participant's preprocessed BOLD runs (subjectID as text, e.g. '154').
%
% For each of the three runs, the anatomical brain mask is resampled onto the BOLD grid and multiplied into
% the BOLD (AFNI), and the masked BOLD is smoothed with an 8 mm FWHM Gaussian
% kernel (SPM12).
%
% Inputs:  data/derivatives/fmriprep/sub-<id>/ (step 2): *_space-MNI152NLin2009cAsym_desc-preproc_bold.nii.gz
%          and the anatomical *_space-MNI152NLin2009cAsym_desc-brain_mask.nii.gz
% Outputs: results/preproc/sub-<id>/anatmask-<bold>.nii       masked, unsmoothed (RSA, step 8)
%          results/preproc/sub-<id>/s8mm-anatmask-<bold>.nii  masked, 8 mm FWHM (GLMs, steps 6-7)
%          where <bold> = sub-<id>_ses-1_task-valuegrid_run-0<r>_space-MNI152NLin2009cAsym_desc-preproc_bold
% Paper:   Methods (additional preprocessing); used by every imaging result.
% Needs AFNI (3dresample, 3dcalc) on the PATH that MATLAB's system() sees, and SPM12.

root = fileparts(mfilename('fullpath'));
fmriprepDir = fullfile(root, 'data', 'derivatives', 'fmriprep', ['sub-' subjectID]);
outDir = fullfile(root, 'results', 'preproc', ['sub-' subjectID]);
[~, ~] = mkdir(outDir);
spm('defaults', 'FMRI');

% fMRIPrep writes the anatomical mask to anat/ when T1w images from several sessions were combined and to
% ses-1/anat/ when there was one, so look in both.
mask = dir(fullfile(fmriprepDir, '**', 'anat', ['sub-' subjectID '*_space-MNI152NLin2009cAsym_desc-brain_mask.nii.gz']));
assert(isscalar(mask), 'Expected one anatomical brain mask for subject %s.', subjectID);
mask = fullfile(mask.folder, mask.name);
maskOnBoldGrid = fullfile(outDir, 'anatmask.nii');

for r = 1:3
    bold = sprintf('sub-%s_ses-1_task-valuegrid_run-0%d_space-MNI152NLin2009cAsym_desc-preproc_bold', subjectID, r);
    boldFile = fullfile(fmriprepDir, 'ses-1', 'func', [bold '.nii.gz']);
    maskedFile = fullfile(outDir, ['anatmask-' bold '.nii']);

    % The anatomical brain mask onto the BOLD grid (AFNI's default nearest-neighbour resampling), then
    % voxels outside the brain set to zero, written as float.
    afni(sprintf('3dresample -overwrite -input "%s" -master "%s" -prefix "%s"', mask, boldFile, maskOnBoldGrid));
    afni(sprintf('3dcalc -overwrite -a "%s" -b "%s" -float -expr ''a*b'' -prefix "%s"', boldFile, maskOnBoldGrid, maskedFile));

    % The 4D file is passed without a volume index, so SPM smooths every volume.
    matlabbatch{1}.spm.spatial.smooth.data = {maskedFile};
    matlabbatch{1}.spm.spatial.smooth.fwhm = [8 8 8];
    matlabbatch{1}.spm.spatial.smooth.dtype = 0;
    matlabbatch{1}.spm.spatial.smooth.im = 1;
    matlabbatch{1}.spm.spatial.smooth.prefix = 's8mm-';
    spm_jobman('run', matlabbatch);
end
end


function afni(command)
% Run one AFNI command and stop if it fails.
[status, output] = system(command);
assert(status == 0, 'AFNI command failed:\n%s\n%s', command, output);
end
