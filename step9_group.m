% Step 9: group level of every main-text fMRI map: one-sample t-tests, TFCE and ROI values.
%
% What it does: for each map, an SPM12 one-sample t-test across participants and, for each MarsBaR ROI, every
% participant's values at the ROI's voxels. For the six main maps it then runs
% TFCE (MatlabTFCE, 1000 sign flips): two-tailed in the whole brain, and one-tailed (> 0) in each small volume, where
% P_TFCE,SVC = 1 - the maximum of the saved 1 - P map. Step 10 lists the whole-brain clusters and peaks.
%
% Inputs:  subjects.txt; results/firstlevel/<map>/sub-<id>/con_0001.nii (value, grid and 4-8-fold grid maps; steps 6-7)
%          or rsa_s8mm.nii (RSA maps; step 8); rois/wholeBrain.nii (group mask), rois/<roi>_roi.mat (MarsBaR ROIs, for
%          ROI values) and rois/<roi>.nii (small-volume masks).
% Outputs: results/group/<map>/: SPM.mat, spmT_0001.nii and <roi>.mat (ROIall, voxels x subjects; subIDs; tP05, the
%          ROI voxels with P < 0.05, one-sided, in the group t-map); for the six
%          main maps also wholeBrain_tfce1samp_pos.nii and _neg.nii, <roi>_tfce1samp.nii (1 - P_TFCE maps) and
%          tfce_results.txt (P_TFCE,SVC per small volume).
% Paper:   the small-volume-corrected P values of the ROI and joint-ROI results (tfce_results.txt); the maps behind
%          the whole-brain clusters and peak coordinates (listed by step 10); the maps of Figs 1D, 3A and 4B
%          (spmT_0001.nii); the ROI files behind Figs 3B-D, 4C-E and 5A-D and the ROI statistics (steps 11-12).
% Run in MATLAB from any folder: run('step9_group.m'). Needs SPM12, MarsBaR, MatlabTFCE, and the Image Processing and
% Parallel Computing Toolboxes; the TFCE permutations run on a parallel pool.

root = fileparts(mfilename('fullpath'));
spm('defaults', 'FMRI');
spm_jobman('initcfg');
gcp;   % parallel pool (default size) for the TFCE permutations
subIDs = strcat('sub-', splitlines(strtrim(fileread(fullfile(root, 'subjects.txt')))));
brainMask = fullfile(root, 'rois', 'wholeBrain.nii');

%% Group t-tests and ROI values of every map
% MarsBaR ROIs read by steps 11-12: the value ROIs, the functional grid ROIs and the anatomical (RSA) ROIs.
valueRois = {'vmPFC_caudal', 'vmPFC_rostral', 'PCC_dorsal', 'PCC_ventral'};
gridRois = {'funcEC_R', 'funcEC_L', 'funcmPFC'};
foldRois = {'funcEC_R', 'funcmPFC'};
rsaRois = {'anatEC_L', 'anatEC_R', 'anatmPFC'};
% map                      first-level image   explicit mask   ROIs
maps = {
    'value_subjective'       'con_0001.nii'      brainMask       valueRois
    'value_objective'        'con_0001.nii'      brainMask       valueRois
    'grid_subjective'        'con_0001.nii'      brainMask       gridRois
    'grid_objective'         'con_0001.nii'      brainMask       gridRois
    'grid_subjective_fold4'  'con_0001.nii'      brainMask       foldRois
    'grid_subjective_fold5'  'con_0001.nii'      brainMask       foldRois
    'grid_subjective_fold7'  'con_0001.nii'      brainMask       foldRois
    'grid_subjective_fold8'  'con_0001.nii'      brainMask       foldRois
    'rsa_subjective'         'rsa_s8mm.nii'      ''              rsaRois
    'rsa_objective'          'rsa_s8mm.nii'      ''              rsaRois
};
for m = 1:size(maps, 1)
    [name, imageName, explicitMask, rois] = maps{m, :};
    outDir = fullfile(root, 'results', 'group', name);
    [~, ~] = rmdir(outDir, 's');   % start empty: SPM asks before overwriting an existing SPM.mat
    mkdir(outDir);
    images = fullfile(root, 'results', 'firstlevel', name, subIDs, imageName);

    % One-sample t-test
    matlabbatch = {};
    matlabbatch{1}.spm.stats.factorial_design.dir = {outDir};
    matlabbatch{1}.spm.stats.factorial_design.des.t1.scans = images;
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im = 0;
    matlabbatch{1}.spm.stats.factorial_design.masking.em = {explicitMask};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;
    matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(outDir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(outDir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name = name;
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = 1;
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;
    spm_jobman('run', matlabbatch);

    % ROI files: every participant's values at the ROI's voxels, and the voxels with P < 0.05 (one-sided,
    % uncorrected) in the group t-map, over which step 12 averages the 4- to 8-fold controls.
    for r = 1:numel(rois)
        roiFile = fullfile(root, 'rois', [rois{r} '_roi.mat']);
        voxelValues = cellfun(@(f) roi_values(roiFile, f), images, 'UniformOutput', false);
        out.ROIall = cat(1, voxelValues{:})';   % voxels x subjects
        out.subIDs = subIDs;
        out.tP05 = roi_values(roiFile, fullfile(outDir, 'spmT_0001.nii')) > spm_invTcdf(0.95, numel(subIDs) - 1);
        save(fullfile(outDir, [rois{r} '.mat']), '-struct', 'out');
    end
end

%% TFCE in the whole brain and the small volumes
% Whole brain: two-tailed, for the clusters of both signs that step 10 lists. Small volumes: one-tailed (> 0), giving
% P_TFCE,SVC. Each family is tested first in its joint ROI: value_all (the four value ROIs), funcGrid (the three
% functional grid ROIs) and anatGrid (the three anatomical ROIs).
valueVolumes = {'value_all', 'vmPFC_rostral', 'PCC_ventral'};
gridVolumes = {'funcGrid', 'funcEC_R', 'funcEC_L', 'funcmPFC'};
rsaVolumes = {'anatGrid', 'anatEC_L', 'anatEC_R', 'anatmPFC'};
% map                 first-level image   small volumes
tfceMaps = {
    'value_subjective'  'con_0001.nii'      valueVolumes
    'value_objective'   'con_0001.nii'      valueVolumes
    'grid_subjective'   'con_0001.nii'      gridVolumes
    'grid_objective'    'con_0001.nii'      gridVolumes
    'rsa_subjective'    'rsa_s8mm.nii'      rsaVolumes
    'rsa_objective'     'rsa_s8mm.nii'      rsaVolumes
};
for m = 1:size(tfceMaps, 1)
    [name, imageName, volumes] = tfceMaps{m, :};
    outDir = fullfile(root, 'results', 'group', name);
    V = spm_vol(char(fullfile(root, 'results', 'firstlevel', name, subIDs, imageName)));
    Y = spm_read_vols(V);   % participants' images, x by y by z by participant
    tfce_two_tailed(Y, brainMask, fullfile(outDir, 'wholeBrain'), V(1));
    fid = fopen(fullfile(outDir, 'tfce_results.txt'), 'w');
    fprintf(fid, 'roi_name\tp_value_tfce\n');
    for r = 1:numel(volumes)
        P = tfce_one_tailed(Y, fullfile(root, 'rois', [volumes{r} '.nii']), fullfile(outDir, volumes{r}), V(1));
        fprintf(fid, '%s\t%.6f\n', volumes{r}, P);
    end
    fclose(fid);
end


function voxelValues = roi_values(roiFile, imageFile)
% Values of an image at the voxels of a MarsBaR ROI, nearest neighbour.
xyz = voxpts(maroi(roiFile), imageFile);
voxelValues = spm_sample_vol(spm_vol(imageFile), xyz(1, :), xyz(2, :), xyz(3, :), 0);
end


function P = tfce_one_tailed(Y, maskFile, prefix, V)
% One-tailed (> 0) TFCE of the subject images inside a small volume, with MatlabTFCE's defaults written out (H = 2,
% E = 0.5, 26-connectivity, dh = 0.1). Saves the 1 - P map and returns P_TFCE = 1 - its maximum.
Y = mask_images(Y, maskFile);
pMap = matlab_tfce('onesample', 1, Y, [], [], 1000, 2, 0.5, 26, 0.1);
V.fname = [prefix '_tfce1samp.nii'];
spm_write_vol(V, 1 - pMap);
P = 1 - max(spm_read_vols(spm_vol(V.fname)), [], 'all');
end


function tfce_two_tailed(Y, maskFile, prefix, V)
% Two-tailed TFCE of the subject images in the whole brain, same settings; saves the 1 - P map of each sign.
Y = mask_images(Y, maskFile);
[pPositive, pNegative] = matlab_tfce('onesample', 2, Y, [], [], 1000, 2, 0.5, 26, 0.1);
V.fname = [prefix '_tfce1samp_pos.nii'];
spm_write_vol(V, 1 - pPositive);
V.fname = [prefix '_tfce1samp_neg.nii'];
spm_write_vol(V, 1 - pNegative);
end


function Y = mask_images(Y, maskFile)
% Voxels outside the mask are set to NaN, which MatlabTFCE leaves out.
mask = spm_read_vols(spm_vol(maskFile));
Y(repmat(~mask, 1, 1, 1, size(Y, 4))) = NaN;
end
