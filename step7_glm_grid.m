function step7_glm_grid(subjectID)
% Step 7: subject-level grid GLMs (GLMgrid) for one participant (subjectID as text, e.g. '154').
%
% At the second shape's onset a parametric modulator cos(k*theta), where theta is the direction of the
% decision vector (shape 1 to shape 2) through value space, measured from the probability axis. The grid
% orientation is fixed at 0. Every regressor is specified
% separately for the two shape sets, and the modulator is z-scored within each run and set. Six GLMs:
% 6-fold in subjective and in objective value space (Fig. 3A-B), and 4-, 5-, 7- and 8-fold in subjective
% value space (Fig. 3C controls). The contrast is the modulator's mean over both sets and all runs.
%
% Inputs:  data/behavior/task1_run<r>_<id>_*.mat (task logs)
%          results/preproc/sub-<id>/s8mm-anatmask-*_desc-preproc_bold.nii (step 3)
%          data/derivatives/fmriprep/sub-<id>/ses-1/func/*_desc-confounds_timeseries.tsv (framewise displacement)
%          results/models/parameters.csv (rho, alpha; step 4)
% Outputs: results/firstlevel/<analysis>/sub-<id>/ for grid_subjective, grid_objective, grid_subjective_fold4,
%          grid_subjective_fold5, grid_subjective_fold7 and grid_subjective_fold8: SPM.mat, beta_*.nii,
%          con_0001.nii (cos(k*theta), both shape sets) and spmT_0001.nii
% Paper:   Figs. 3A-C and the grid ROI results; the 6-fold subjective maps also feed Figs. 3D and 5.
% Needs SPM12 and the Statistics and Machine Learning Toolbox.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
spm('defaults', 'FMRI');
spm_jobman('initcfg');

params = readtable(fullfile(root, 'results', 'models', 'parameters.csv'));
p = params(string(params.subject) == subjectID, :);
assert(height(p) == 1, 'Expected one row for subject %s in parameters.csv.', subjectID);

runs = [load_run(root, subjectID, 1), load_run(root, subjectID, 2), load_run(root, subjectID, 3)];
subjTheta = cell(1, 3);
objTheta = cell(1, 3);
for r = 1:3
    t = runs(r).trials;
    prob1 = [t.Prob1]';  amount1 = [t.Mgnt1]';   % first shape: probability (x10%) and amount ($), 1-10
    prob2 = [t.Prob2]';  amount2 = [t.Mgnt2]';   % second shape
    % Objective space: the probability and amount codes themselves (1-10 on both axes).
    objTheta{r} = decision_angle(prob1, prob2, amount1, amount2);
    % Subjective space: w(p) and amount^rho, each shape's coordinates rescaled to [0 1] by that shape's
    % minimum and maximum in the run.
    subjTheta{r} = decision_angle(normalize(prelec_weight(prob1 / 10, p.alpha), 'range', [0 1]), ...
        normalize(prelec_weight(prob2 / 10, p.alpha), 'range', [0 1]), ...
        normalize(amount1 .^ p.rho, 'range', [0 1]), normalize(amount2 .^ p.rho, 'range', [0 1]));
end

firstlevel = fullfile(root, 'results', 'firstlevel');
grid_glm(fullfile(firstlevel, 'grid_subjective', ['sub-' subjectID]), runs, subjTheta, 6);
grid_glm(fullfile(firstlevel, 'grid_objective', ['sub-' subjectID]), runs, objTheta, 6);
% Fig. 3C: other rotational symmetries, in subjective value space.
grid_glm(fullfile(firstlevel, 'grid_subjective_fold4', ['sub-' subjectID]), runs, subjTheta, 4);
grid_glm(fullfile(firstlevel, 'grid_subjective_fold5', ['sub-' subjectID]), runs, subjTheta, 5);
grid_glm(fullfile(firstlevel, 'grid_subjective_fold7', ['sub-' subjectID]), runs, subjTheta, 7);
grid_glm(fullfile(firstlevel, 'grid_subjective_fold8', ['sub-' subjectID]), runs, subjTheta, 8);
end


function theta = decision_angle(prob1, prob2, amount1, amount2)
% Direction of the step from shape 1 to shape 2, in [0, 2*pi): probability difference on the x axis,
% amount difference on the y axis.
[~, theta] = grid_angle(prob2 - prob1, amount2 - amount1);
theta = mod(theta', 2 * pi);
end


function grid_glm(outDir, runs, theta, fold)
% One GLMgrid with the modulator cos(fold * theta). Regressors in each run: for shape set 1, then 2,
% shape 1, shape 2, shape 2 x cos(fold*theta), choice L and choice R; then the FD spikes.
cond = cell(1, numel(runs));
for r = 1:numel(runs)
    cond{r} = [set_conditions(runs(r), 1, theta{r}, fold), set_conditions(runs(r), 2, theta{r}, fold)];
end
fit_glm(outDir, runs, cond, sprintf('cos(%d*theta): both shape sets', fold), [0 0 1 0 0 0 0 1 0 0]);
end


function cond = set_conditions(thisRun, shapeSet, theta, fold)
% One shape set's events: shape 1 (2 s), shape 2 modulated by cos(fold*theta) (z-scored within the run
% and set), and the button presses.
inSet = thisRun.world == shapeSet;
noPmod = struct('name', {}, 'param', {}, 'poly', {});
gridPmod = struct('name', sprintf('cos(%d*theta)', fold), 'param', zscore(cos(fold * theta(inSet))), 'poly', 1);
setName = sprintf(': set %d', shapeSet);
cond = [condition(['shape 1 onset' setName], thisRun.shape1Onset(inSet), 2, noPmod), ...
        condition(['shape 2 onset' setName], thisRun.shape2Onset(inSet), 0, gridPmod), ...
        condition(['choice L' setName], thisRun.choiceOnset(inSet & thisRun.choice == 1), 0, noPmod), ...
        condition(['choice R' setName], thisRun.choiceOnset(inSet & thisRun.choice == 2), 0, noPmod)];
end


function thisRun = load_run(root, subjectID, r)
% One run: the analysed trials, their event onsets, the BOLD volumes and the FD spike regressors.
nDummy = 5;   % fMRIPrep --dummy-scans 5: the first 5 volumes are dropped
logFile = dir(fullfile(root, 'data', 'behavior', sprintf('task1_run%d_%s_*.mat', r, subjectID)));
assert(isscalar(logFile), 'Expected one task log for subject %s, run %d.', subjectID, r);
task = load(fullfile(logFile.folder, logFile.name), 'experimentInfo', 'experimentLog');
trials = task.experimentLog;
trials([trials.practiceTrial] == 1) = [];   % the 6 practice trials at the start of run 1
trials(isnan([trials.RT])) = [];             % missed responses (that pair was shown again later)
thisRun.trials = trials;
thisRun.world = [trials.world]';             % shape set
thisRun.choice = [trials.choice]';           % 1 = left (shape 1 chosen), 2 = right (shape 2 chosen)
t0 = task.experimentInfo.TRs(nDummy + 1);    % scanner pulse of the first volume kept
thisRun.shape1Onset = [trials.stim1Onset]' - t0;
thisRun.shape2Onset = [trials.stim2Onset]' - t0;
thisRun.choiceOnset = [trials.choiceMade]' - t0;

bold = sprintf('sub-%s_ses-1_task-valuegrid_run-0%d', subjectID, r);
scans = cellstr(spm_select('expand', fullfile(root, 'results', 'preproc', ['sub-' subjectID], ...
    ['s8mm-anatmask-' bold '_space-MNI152NLin2009cAsym_desc-preproc_bold.nii'])));
thisRun.scans = scans(nDummy + 1:end);

% One regressor per volume with framewise displacement >= 0.9 mm (the first volume's FD counts as 0).
confounds = tdfread(fullfile(root, 'data', 'derivatives', 'fmriprep', ['sub-' subjectID], 'ses-1', 'func', ...
    [bold '_desc-confounds_timeseries.tsv']));
fd = [0; str2double(cellstr(confounds.framewise_displacement(2:end, :)))];
thisRun.spikes = double((1:numel(fd))' == find(fd >= 0.9)');
thisRun.spikes(1:nDummy, :) = [];   % a spike in a dropped volume leaves an all-zero column
end


function c = condition(name, onsets, duration, pmod)
% One SPM condition, orthogonalisation off.
c = struct('name', name, 'onset', onsets, 'duration', duration, 'tmod', 0, 'pmod', pmod, 'orth', 0);
end


function fit_glm(outDir, runs, cond, conName, conPerRun)
% Specify and estimate one SPM model over the three runs, then the t-contrast conPerRun averaged over runs.
if isfolder(outDir), rmdir(outDir, 's'); end   % SPM will not overwrite an existing SPM.mat
mkdir(outDir);

spec.dir = {outDir};
spec.timing.units = 'secs';
spec.timing.RT = 1.3;
spec.timing.fmri_t = 46;     % microtime resolution
spec.timing.fmri_t0 = 23;    % microtime onset
weights = [];
for r = 1:numel(runs)
    R = runs(r).spikes;
    regFile = fullfile(outDir, sprintf('R%d.mat', r));
    save(regFile, 'R');
    spec.sess(r).scans = runs(r).scans;
    spec.sess(r).cond = cond{r};
    spec.sess(r).multi = {''};
    spec.sess(r).regress = struct('name', {}, 'val', {});
    spec.sess(r).multi_reg = {regFile};
    spec.sess(r).hpf = 128;
    weights = [weights, conPerRun, zeros(1, size(R, 2))]; %#ok<AGROW>
end
spec.fact = struct('name', {}, 'levels', {});
spec.bases.hrf.derivs = [0 0];
spec.volt = 1;
spec.global = 'None';
spec.mthresh = -Inf;   % implicit-mask threshold off: the BOLD is already brain-masked (step 3)
spec.mask = {''};
spec.cvi = 'AR(1)';

matlabbatch{1}.spm.stats.fmri_spec = spec;
matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(outDir, 'SPM.mat')};
matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
matlabbatch{3}.spm.stats.con.spmmat = {fullfile(outDir, 'SPM.mat')};
matlabbatch{3}.spm.stats.con.consess{1}.tcon.name = conName;
matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = weights / sum(weights);
matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
matlabbatch{3}.spm.stats.con.delete = 0;
spm_jobman('run', matlabbatch);
end
