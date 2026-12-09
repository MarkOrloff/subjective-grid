function step8_rsa(subjectID)
% Step 8: cross-set searchlight RSA of the 2D positional code, in objective and subjective value space.
%
% For one participant (subjectID as text, e.g. '151'):
%   1. Category GLM on the unsmoothed, brain-masked BOLD: one regressor per category (a 2 x 2 block of
%      neighbouring shapes; 23 categories) and shape set, and one t-contrast per regressor.
%   2. Searchlight (100 voxels): the Euclidean distances between the t-patterns of the shape-set-1 and the
%      shape-set-2 categories form a 23 x 23 neural RDM, which is correlated (Pearson r; upper triangle,
%      with diagonal, of the symmetrised RDM) with the Euclidean distances between the categories' positions
%      in objective value space and in this participant's subjective value space (amount^rho, Prelec
%      w(p; alpha)). The mean r over 1000 shuffles of the model RDM is subtracted.
%   3. The map is smoothed with an 8 mm FWHM kernel.
%
% Inputs:  data/behavior/task1_run<r>_<id>_*.mat (task logs)
%          data/derivatives/fmriprep/sub-<id>/ses-1/func/*_desc-confounds_timeseries.tsv (framewise displacement)
%          results/preproc/sub-<id>/anatmask-*_desc-preproc_bold.nii (step 3)
%          results/models/parameters.csv (rho, alpha; step 4)
%          rois/wholeBrain.nii, rois/searchlight_100.mat
% Outputs: results/firstlevel/rsa_categories/sub-<id>/  SPM.mat, spmT_*.nii (one per category and shape set)
%          results/firstlevel/rsa_subjective/sub-<id>/  rsa.nii, rsa_s8mm.nii (rsa_s8mm.nii enters the group test)
%          results/firstlevel/rsa_objective/sub-<id>/   rsa.nii, rsa_s8mm.nii
% Paper:   Figs. 4B-E and the positional-code results.
% Needs SPM12 and the Statistics and Machine Learning Toolbox. The searchlight loop runs on a parallel pool if one
% is open.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
spm('defaults', 'FMRI');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);
nDummy = 5;   % volumes dropped at the start of each run

%% 1. Category GLM
glmDir = fullfile(root, 'results', 'firstlevel', 'rsa_categories', ['sub-' subjectID]);
if isfolder(glmDir), rmdir(glmDir, 's'); end   % SPM will not overwrite an existing SPM.mat
mkdir(glmDir);

spec.dir = {glmDir};
spec.timing.units = 'secs';
spec.timing.RT = 1.3;
spec.timing.fmri_t = 46;
spec.timing.fmri_t0 = 23;
spec.fact = struct('name', {}, 'levels', {});
spec.bases.hrf.derivs = [0 0];
spec.volt = 1;
spec.global = 'None';
spec.mthresh = -Inf;
spec.mask = {''};
spec.cvi = 'AR(1)';
% Other session settings (e.g. the 128 s high-pass filter) are SPM12 defaults.
column = cell(1, 3);
nSpikes = zeros(1, 3);
for r = 1:3
    [spec.sess(r), column{r}, nSpikes(r)] = category_session(root, subjectID, r, glmDir, nDummy);
end

% One contrast per category and shape set: the mean of that regressor over the runs that have it.
conCategory = [];   % category of spmT_0001, spmT_0002, ...
con.spmmat = {fullfile(glmDir, 'SPM.mat')};
con.delete = 0;
for w = 1:2
    for c = 1:25
        weights = [];
        for r = 1:3
            weights = [weights, (1:numel(spec.sess(r).cond)) == column{r}(w, c), zeros(1, nSpikes(r))]; %#ok<AGROW>
        end
        if any(weights)
            con.consess{numel(conCategory) + 1}.tcon = struct('name', sprintf('shape 1+2 onsets: W%d, group %d', w, c), ...
                'weights', weights / sum(weights), 'sessrep', 'none');
            conCategory(end + 1) = c; %#ok<AGROW>
        end
    end
end

matlabbatch{1}.spm.stats.fmri_spec = spec;
matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(glmDir, 'SPM.mat')};
matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
matlabbatch{3}.spm.stats.con = con;
spm_jobman('run', matlabbatch);

%% 2. Searchlight RSA
% Rows of the RDMs are the categories in ascending order. A category's first contrast is its shape-set-1
% map and its last contrast its shape-set-2 map.
cats = unique(conCategory);
set1 = tmaps(glmDir, arrayfun(@(c) find(conCategory == c, 1, 'first'), cats));
set2 = tmaps(glmDir, arrayfun(@(c) find(conCategory == c, 1, 'last'), cats));

% Category positions are block centres, e.g. $5.50 and 35% for the $5-6, 30-40% block.
categoryOf = category_grid();
centre = zeros(numel(cats), 2);
for k = 1:numel(cats)
    [probRow, amountCol] = find(categoryOf == cats(k));
    centre(k, :) = [mean(amountCol), mean(probRow)];   % amount in $, probability in tens of %
end
% Subjective positions: each warped axis is rescaled to 0-1 across the categories.
params = readtable(fullfile(root, 'results', 'models', 'parameters.csv'));
p = params(string(params.subject) == subjectID, :);
assert(height(p) == 1, 'Expected one row for subject %s in parameters.csv.', subjectID);
subjective = [normalize(centre(:, 1) .^ p.rho, 'range'), normalize(prelec_weight(centre(:, 2) / 10, p.alpha), 'range')];
objRdm = selectriu(pdist2(centre, centre));
subjRdm = selectriu(pdist2(subjective, subjective));

% Null: the model RDM's entries in random order.
rng(9 + str2double(subjectID))  % fixed seed per participant; the paper's runs were not seeded
objNull = shuffles(objRdm, 1000);
subjNull = shuffles(subjRdm, 1000);

searchlights = load(fullfile(root, 'rois', 'searchlight_100.mat'), 'LI', 'voxel');
LI = searchlights.LI;
rsaObj = nan(numel(LI), 1);
rsaSubj = nan(numel(LI), 1);
parfor s = 1:numel(LI)
    brainRdm = selectriu(neural_rdm(set1(:, LI{s}), set2(:, LI{s})));
    rsaObj(s) = corr(brainRdm, objRdm) - mean(corr(brainRdm, objNull));
    rsaSubj(s) = corr(brainRdm, subjRdm) - mean(corr(brainRdm, subjNull));
end

%% 3. Maps at the searchlight centres, smoothed
% The maps take this image's grid and data type; it must be a float image to hold NaN.
template = spm_vol(fullfile(root, 'rois', 'wholeBrain.nii'));
write_map(template, searchlights.voxel, rsaObj, fullfile(root, 'results', 'firstlevel', 'rsa_objective', ['sub-' subjectID]));
write_map(template, searchlights.voxel, rsaSubj, fullfile(root, 'results', 'firstlevel', 'rsa_subjective', ['sub-' subjectID]));
end


function [sess, column, nSpikes] = category_session(root, subjectID, r, glmDir, nDummy)
% One run of the category GLM. column(set, category) is that regressor's position in sess.cond (0 = no trials).
boldFile = fullfile(root, 'results', 'preproc', ['sub-' subjectID], ...
    sprintf('anatmask-sub-%s_ses-1_task-valuegrid_run-0%d_space-MNI152NLin2009cAsym_desc-preproc_bold.nii', subjectID, r));
scans = cellstr(spm_select('expand', boldFile));
sess.scans = scans(nDummy + 1:end);

logFile = dir(fullfile(root, 'data', 'behavior', sprintf('task1_run%d_%s_*.mat', r, subjectID)));
assert(isscalar(logFile), 'Expected one task log for subject %s, run %d.', subjectID, r);
task = load(fullfile(logFile.folder, logFile.name), 'experimentInfo', 'experimentLog');
t0 = task.experimentInfo.TRs(nDummy + 1);   % scanner pulse of the first volume kept
trials = task.experimentLog;
trials([trials.practiceTrial] == 1) = [];
trials(isnan([trials.RT])) = [];   % missed responses
world = [trials.world];            % shape set
choice = [trials.choice];          % 1 = left, 2 = right
categoryOf = category_grid();
category1 = categoryOf(sub2ind([10 10], [trials.Prob1], [trials.Mgnt1]));
category2 = categoryOf(sub2ind([10 10], [trials.Prob2], [trials.Mgnt2]));
onset1 = [trials.stim1Onset] - t0;
onset2 = [trials.stim2Onset] - t0;
choiceOnset = [trials.choiceMade] - t0;

% Shape onsets, first and second shape pooled, 2 s each.
sess.cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'orth', {});
column = zeros(2, 25);
for w = 1:2
    for c = 1:25
        onsets = sort([onset1(world == w & category1 == c), onset2(world == w & category2 == c)])';
        if ~isempty(onsets)
            sess.cond(end + 1) = struct('name', sprintf('shape onsets: W%d, group %d', w, c), ...
                'onset', onsets, 'duration', 2, 'tmod', 0, 'orth', 0);
            column(w, c) = numel(sess.cond);
        end
    end
end
% Left and right choices for each shape set.
for w = 1:2
    sess.cond(end + 1) = struct('name', sprintf('L choice made: W%d', w), ...
        'onset', choiceOnset(choice == 1 & world == w), 'duration', 0, 'tmod', 0, 'orth', 0);
    sess.cond(end + 1) = struct('name', sprintf('R choice made: W%d', w), ...
        'onset', choiceOnset(choice == 2 & world == w), 'duration', 0, 'tmod', 0, 'orth', 0);
end

% One regressor per volume with framewise displacement >= 0.9 mm (the first volume's FD counts as 0).
confounds = tdfread(fullfile(root, 'data', 'derivatives', 'fmriprep', ['sub-' subjectID], 'ses-1', 'func', ...
    sprintf('sub-%s_ses-1_task-valuegrid_run-0%d_desc-confounds_timeseries.tsv', subjectID, r)));
fd = [0; str2double(cellstr(confounds.framewise_displacement(2:end, :)))];
R = double((1:numel(fd))' == find(fd >= 0.9)');
R(1:nDummy, :) = [];   % a spike in a dropped volume leaves an all-zero column
nSpikes = size(R, 2);
sess.multi_reg = {fullfile(glmDir, sprintf('R%d.mat', r))};
save(sess.multi_reg{1}, 'R');
end


function categoryOf = category_grid()
% Category (1-25) of each shape in the 10 x 10 attribute grid (rows: probability 10-100%, columns: amount
% $1-10): 2 x 2 blocks of neighbouring shapes, numbered along amount, then probability.
categoryOf = kron(reshape(1:25, 5, 5)', ones(2));
end


function patterns = tmaps(glmDir, contrasts)
% t-maps of the given contrasts, one row per contrast.
files = fullfile(glmDir, compose('spmT_%04d.nii', contrasts(:)));
patterns = reshape(spm_read_vols(spm_vol(char(files))), [], numel(contrasts))';
end


function rdm = neural_rdm(set1, set2)
% Euclidean distance between each shape-set-1 pattern (rows of set1) and each shape-set-2 pattern (rows of
% set2). Zeros are voxels outside the analysis mask. Each pattern is z-scored over its voxels, and each pair
% again over the voxels both patterns have.
set1(set1 == 0) = NaN;
set2(set2 == 0) = NaN;
set1 = zscore_rows(set1);
set2 = zscore_rows(set2);
rdm = nan(size(set1, 1), size(set2, 1));
for i = 1:size(set1, 1)
    for j = 1:size(set2, 1)
        both = ~isnan(set1(i, :)) & ~isnan(set2(j, :));
        rdm(i, j) = pdist2(zscore_rows(set1(i, both)), zscore_rows(set2(j, both)));
    end
end
end


function z = zscore_rows(x)
% z-score each row, ignoring NaNs.
z = (x - mean(x, 2, 'omitnan')) ./ std(x, 0, 2, 'omitnan');
end


function v = selectriu(rdm)
% Upper triangle, with diagonal, of (rdm + rdm')/2, which averages the two shape-set orders of each
% category pair. NaN entries are dropped.
rdm = (rdm + rdm') / 2;
v = rdm(triu(true(size(rdm))));
v = v(~isnan(v));
end


function null = shuffles(rdm, n)
% n random permutations of an RDM vector, one per column.
null = zeros(numel(rdm), n);
for k = 1:n
    null(:, k) = rdm(randperm(numel(rdm)));
end
end


function write_map(template, centres, values, outDir)
% Searchlight values at their centre voxels (NaN elsewhere) to rsa.nii, smoothed (8 mm FWHM) to rsa_s8mm.nii.
[~, ~] = mkdir(outDir);
map = NaN(template.dim);
map(centres) = values;
template.fname = fullfile(outDir, 'rsa.nii');
spm_write_vol(template, map);
matlabbatch{1}.spm.spatial.smooth.data = {template.fname};
matlabbatch{1}.spm.spatial.smooth.fwhm = [8 8 8];
matlabbatch{1}.spm.spatial.smooth.dtype = 0;
matlabbatch{1}.spm.spatial.smooth.im = 1;   % implicit mask: voxels that are NaN stay NaN
matlabbatch{1}.spm.spatial.smooth.prefix = 's8mm_';
spm_jobman('run', matlabbatch);
movefile(fullfile(outDir, 's8mm_rsa.nii'), fullfile(outDir, 'rsa_s8mm.nii'));
end
