function step6_glm_value(subjectID)
% Step 6: subject-level value-difference GLMs (GLMvalue) for one participant (subjectID as text, e.g. '154').
%
% Two GLMs that differ only in the parametric modulator at the second shape's onset: the value of the
% chosen minus the unchosen option, from the subjective model (Prelec w(p; alpha) * amount^rho) or the
% objective model (probability * amount). The three runs are estimated together; the contrast is the
% modulator's mean over runs.
%
% Inputs:  data/behavior/task1_run<r>_<id>_*.mat (task logs)
%          results/preproc/sub-<id>/s8mm-anatmask-*_desc-preproc_bold.nii (step 3)
%          data/derivatives/fmriprep/sub-<id>/ses-1/func/*_desc-confounds_timeseries.tsv (framewise displacement)
%          results/models/parameters.csv (rho, alpha; step 4)
% Outputs: results/firstlevel/value_subjective/sub-<id>/ and results/firstlevel/value_objective/sub-<id>/:
%          SPM.mat, beta_*.nii, con_0001.nii (value difference) and spmT_0001.nii
% Paper:   Fig. 1D and the value-difference ROI results; the subjective maps also feed Fig. 5.
% Needs SPM12 and the Statistics and Machine Learning Toolbox.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
spm('defaults', 'FMRI');
spm_jobman('initcfg');

params = readtable(fullfile(root, 'results', 'models', 'parameters.csv'));
p = params(string(params.subject) == subjectID, :);
assert(height(p) == 1, 'Expected one row for subject %s in parameters.csv.', subjectID);

runs = [load_run(root, subjectID, 1), load_run(root, subjectID, 2), load_run(root, subjectID, 3)];
subjCond = cell(1, 3);
objCond = cell(1, 3);
for r = 1:3
    t = runs(r).trials;
    prob1 = [t.Prob1]';  amount1 = [t.Mgnt1]';   % first shape: probability (x10%) and amount ($), 1-10
    prob2 = [t.Prob2]';  amount2 = [t.Mgnt2]';   % second shape
    subjDiff = prelec_weight(prob1 / 10, p.alpha) .* amount1 .^ p.rho ...
        - prelec_weight(prob2 / 10, p.alpha) .* amount2 .^ p.rho;
    objDiff = prob1 .* amount1 - prob2 .* amount2;   % on the 1-10 codes; the scale is removed by z-scoring
    % Shape 1 minus shape 2 becomes chosen minus unchosen by flipping the sign when shape 2 was chosen.
    chose2 = runs(r).choice == 2;
    subjDiff(chose2) = -subjDiff(chose2);
    objDiff(chose2) = -objDiff(chose2);
    subjCond{r} = value_conditions(runs(r), subjDiff);
    objCond{r} = value_conditions(runs(r), objDiff);
end

% Regressors in each run: shape 1, shape 2, shape 2 x value difference, choice L, choice R, FD spikes.
fit_glm(fullfile(root, 'results', 'firstlevel', 'value_subjective', ['sub-' subjectID]), runs, subjCond, ...
    'ValueChosenDifference', [0 0 1 0 0]);
fit_glm(fullfile(root, 'results', 'firstlevel', 'value_objective', ['sub-' subjectID]), runs, objCond, ...
    'ValueChosenDifference', [0 0 1 0 0]);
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


function cond = value_conditions(thisRun, valueDiff)
% Shape 1 (2 s), shape 2 modulated by the value difference (z-scored within the run), and the button presses.
noPmod = struct('name', {}, 'param', {}, 'poly', {});
valuePmod = struct('name', 'valueChosenDiff', 'param', zscore(valueDiff), 'poly', 1);
cond = [condition('shape 1 onset', thisRun.shape1Onset, 2, noPmod), ...
        condition('shape 2 onset', thisRun.shape2Onset, 0, valuePmod), ...
        condition('choice L', thisRun.choiceOnset(thisRun.choice == 1), 0, noPmod), ...
        condition('choice R', thisRun.choiceOnset(thisRun.choice == 2), 0, noPmod)];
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
spec.timing.fmri_t = 16;    % microtime resolution
spec.timing.fmri_t0 = 8;    % microtime onset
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
