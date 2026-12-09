% step5_behavior.m
% Behaviour in each participant's subjective value space (prospect-theory parameters from step 4):
% two-step mixed-effects regression of response time (RT) on |subjective value difference| and Euclidean
% distance; the same two steps within each participant (the distance effect of the brain-behaviour
% correlations); mixed-effects logistic regression of model-consistent choice; and two checks on the
% decision vectors: their angles cover the circle (Kuiper test) and on- and off-grid distances match.
% Inputs:  subjects.txt; results/models/parameters.csv (step 4);
%          data/behavior/task1_run<r>_<id>_<timestamp>.mat (task logs)
% Outputs: results/behavior/rt_regression.csv       fixed effects of the two RT steps
%          results/behavior/choice_consistency.csv  fixed effects of the consistency model
%          results/behavior/distance_effect.csv     per-participant distance effect on RT (subject, beta)
%          results/behavior/decision_vectors.csv    per-participant P values of the Kuiper and on/off-grid tests
%          results/figures/fig2a_rt_value.pdf, fig2b_rt_distance.pdf, fig2c_consistency_distance.pdf
% Paper:   Figs. 2A-C and the decision-vector checks in Results. distance_effect.csv feeds the brain-behaviour
%          correlations (Figs. 3D and 4E).
% Run:     step5_behavior in MATLAB (paths come from this file's location).
% Needs the Statistics and Machine Learning Toolbox, and CircStat (circ_kuipertest) on the MATLAB path.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
behaviorDir = fullfile(root, 'results', 'behavior');
figureDir = fullfile(root, 'results', 'figures');
[~, ~] = mkdir(behaviorDir);
[~, ~] = mkdir(figureDir);

subjects = readmatrix(fullfile(root, 'subjects.txt'));
params = readtable(fullfile(root, 'results', 'models', 'parameters.csv'));

%% Analysed trials: runs 1-3 without the practice trials and missed responses
trialTables = cell(numel(subjects), 1);
for s = 1:numel(subjects)
    p = params(params.subject == subjects(s), :);
    trialTables{s} = subjectTrials(root, subjects(s), p.rho, p.alpha);
end
T = vertcat(trialTables{:});

%% Figs. 2A and 2B: two-step mixed-effects regression of RT
% Distance is partly confounded with value difference, so step 1 regresses log RT on |subjective value
% difference| and step 2 regresses the step-1 residuals on Euclidean distance. fitlme defaults throughout;
% the residuals are conditional (each participant's random slope removed too).
rtValue = fitlme(T, 'rtZ ~ -1 + absUZ + (-1 + absUZ | subject)');
T.rtResidual = residuals(rtValue);
rtDistance = fitlme(T, 'rtResidual ~ -1 + distZ + (1 + distZ | subject)');
rtStats = [fixedEffect(rtValue, 'absUZ'); fixedEffect(rtDistance, 'distZ')];
writetable(rtStats, fullfile(behaviorDir, 'rt_regression.csv'));

%% Fig. 2C: mixed-effects logistic regression of model-consistent choice
% Both regressors are estimated jointly.
consistency = fitglme(T, 'consistent ~ absUZ + distZ + (1 + absUZ + distZ | subject)', ...
    'Distribution', 'binomial', 'Link', 'logit');
consistencyStats = [fixedEffect(consistency, '(Intercept)'); fixedEffect(consistency, 'absUZ'); ...
    fixedEffect(consistency, 'distZ')];
writetable(consistencyStats, fullfile(behaviorDir, 'choice_consistency.csv'));

%% Per participant: distance effect on RT, angle coverage and on/off-grid distances
n = numel(subjects);
distanceEffect = zeros(n, 1);
kuiperObjective = zeros(n, 1);
kuiperSubjective = zeros(n, 1);
onOffObjective = zeros(n, 1);
onOffSubjective = zeros(n, 1);
for s = 1:n
    S = T(T.subject == subjects(s), :);
    % The two RT steps as ordinary regressions (with intercepts) within the participant.
    step1 = fitlm(S, 'rtZ ~ absUZ');
    S.rtResidual = step1.Residuals.Raw;  % this participant's own step-1 residuals
    step2 = fitlm(S, 'rtResidual ~ distZ');
    distanceEffect(s) = step2.Coefficients{'distZ', 'Estimate'};
    kuiperObjective(s) = kuiperVsEven(S.angleObj);
    kuiperSubjective(s) = kuiperVsEven(S.angleSubj);
    % Two-sided two-sample t-tests of decision-vector length, on-grid against off-grid angles.
    [~, onOffObjective(s)] = ttest2(S.distObj(S.onGridObj), S.distObj(~S.onGridObj));
    [~, onOffSubjective(s)] = ttest2(S.dist(S.onGridSubj), S.dist(~S.onGridSubj));
end
writetable(table(subjects, distanceEffect, 'VariableNames', {'subject', 'beta'}), ...
    fullfile(behaviorDir, 'distance_effect.csv'));
writetable(table(subjects, kuiperObjective, kuiperSubjective, onOffObjective, onOffSubjective, ...
    'VariableNames', {'subject', 'kuiper_p_objective', 'kuiper_p_subjective', 'onoff_p_objective', ...
    'onoff_p_subjective'}), fullfile(behaviorDir, 'decision_vectors.csv'));

fprintf('Fig. 2A, |subjective value difference| on RT: beta = %.2g, P = %.2g\n', rtStats.beta(1), rtStats.p(1));
fprintf('Fig. 2B, Euclidean distance on the RT residuals: beta = %.2g, P = %.2g\n', rtStats.beta(2), rtStats.p(2));
fprintf('|subjective value difference| on consistency: beta = %.2g, P = %.2g\n', ...
    consistencyStats.beta(2), consistencyStats.p(2));
fprintf('Fig. 2C, Euclidean distance on consistency: beta = %.2g, P = %.2g\n', ...
    consistencyStats.beta(3), consistencyStats.p(3));
fprintf('Kuiper test of decision-vector angles, smallest P: objective %.2g, subjective %.2g (CircStat returns 1 for P > 0.10)\n', ...
    min(kuiperObjective), min(kuiperSubjective));
fprintf('On- vs off-grid distance, smallest P: objective %.2g, subjective %.2g\n', ...
    min(onOffObjective), min(onOffSubjective));

%% Figures 2A-C
plotEffect(rtValue, 'absUZ', '|subjective value difference| effect on RT (\beta)', fullfile(figureDir, 'fig2a_rt_value.pdf'));
plotEffect(rtDistance, 'distZ', 'Euclidean distance effect on RT (\beta)', ...
    fullfile(figureDir, 'fig2b_rt_distance.pdf'));
plotEffect(consistency, 'distZ', 'Euclidean distance effect on choice consistency (\beta)', ...
    fullfile(figureDir, 'fig2c_consistency_distance.pdf'));


function T = subjectTrials(root, id, rho, alpha)
% One row per analysed trial of one participant, runs 1-3 in order.
T = table();
for run = 1:3
    f = dir(fullfile(root, 'data', 'behavior', sprintf('task1_run%d_%d_*.mat', run, id)));
    assert(isscalar(f), 'Expected one log for subject %d, run %d.', id, run);
    S = load(fullfile(f.folder, f.name), 'experimentLog');
    trials = S.experimentLog;
    trials([trials.practiceTrial] == 1 | isnan([trials.RT])) = [];  % practice trials, missed responses
    prob1 = [trials.Prob1];  % probability steps 1-10 (10-100%)
    prob2 = [trials.Prob2];
    mag1 = [trials.Mgnt1];  % amounts $1-10
    mag2 = [trials.Mgnt2];
    choice = [trials.choice];  % option chosen, 1 or 2
    % Subjective probability, amount and value (Methods eqs. 1-3).
    P1 = prelec_weight(prob1 / 10, alpha);
    P2 = prelec_weight(prob2 / 10, alpha);
    M1 = mag1 .^ rho;
    M2 = mag2 .^ rho;
    U1 = P1 .* M1;
    U2 = P2 .* M2;
    assert(all(U1 ~= U2), 'Two options with equal utility.');
    % Decision vectors. Subjective space: each of the four attribute vectors is range-normalised to
    % [0 1] within the run. Objective space: raw steps.
    [sqDist, angleSubj, onGridSubj] = grid_angle(normalize(P2, 'range') - normalize(P1, 'range'), ...
        normalize(M2, 'range') - normalize(M1, 'range'));
    [sqDistObj, angleObj, onGridObj] = grid_angle(prob2 - prob1, mag2 - mag1);
    T = [T; table(repmat(id, numel(trials), 1), [trials.RT]', abs(U1 - U2)', sqrt(sqDist)', ...
        double((choice == 1 & U1 > U2) | (choice == 2 & U2 > U1))', angleSubj', onGridSubj', ...
        sqrt(sqDistObj)', angleObj', onGridObj', 'VariableNames', {'subject', 'rt', 'absU', 'dist', ...
        'consistent', 'angleSubj', 'onGridSubj', 'distObj', 'angleObj', 'onGridObj'})]; %#ok<AGROW>
end
% Log RT and both regressors are z-scored within participant.
T.rtZ = zscore(log(T.rt));
T.absUZ = zscore(T.absU);
T.distZ = zscore(T.dist);
end


function row = fixedEffect(model, term)
% One fixed effect of a (generalised) linear mixed model as a table row.
c = model.Coefficients;
i = strcmp(c.Name, term);
row = table(string(term), c.Estimate(i), c.SE(i), c.tStat(i), c.DF(i), c.pValue(i), ...
    'VariableNames', {'term', 'beta', 'se', 't', 'df', 'p'});
end


function p = kuiperVsEven(angle)
% Two-sample Kuiper test (CircStat) of the angles against as many evenly spaced angles over the circle.
% CircStat looks P up in a table and returns 1 for P > 0.10.
theta = deg2rad(mod(rad2deg(angle), 360));  % wrapped to [0, 2*pi) through degrees
n = numel(theta);
p = circ_kuipertest(theta, linspace(0, 2 * pi, n), n, 0);
end


function plotEffect(model, term, yLabel, file)
% Bar = fixed effect, capless error bar = its SE, dots = per-participant betas (fixed effect + random slope).
c = model.Coefficients;
beta = c.Estimate(strcmp(c.Name, term));
se = c.SE(strcmp(c.Name, term));
[re, names] = randomEffects(model);
dots = beta + re(strcmp(names.Name, term));
figure('Position', [100, 100, 200, 500]);
bar(1, beta, 'FaceColor', [8 217 154] / 255, 'EdgeColor', 'k', 'LineWidth', 1);
hold on
errorbar(1, beta, se, 'k-', 'LineWidth', 2, 'CapSize', 0);
scatter(1.6 + 0.1 * (rand(numel(dots), 1) - 0.5), dots, 40, 'k', 'filled', 'MarkerFaceAlpha', 0.6);
yline(0, 'k--');
% Only 0 and the axis limits are labelled; each limit is rounded outward to 1, 1.5, ..., 10 x 10^k.
lim = [-snapOutward(-min([0; beta - se; dots])), snapOutward(max([0; beta + se; dots]))];
set(gca, 'XLim', [0.5, 2], 'XTick', [], 'XColor', 'none', 'YLim', lim, 'YTick', unique([lim(1), 0, lim(2)]), ...
    'TickLength', [0 0], 'FontSize', 12, 'Box', 'off');
ylabel(yLabel);
exportgraphics(gcf, file, 'ContentType', 'vector');
close(gcf);
end


function v = snapOutward(x)
% Smallest value >= x on the grid (1, 1.5, 2, ..., 9.5, 10) x 10^k; 0 for x <= 0.
if x <= 0
    v = 0;
    return
end
steps = (1:0.5:10) * 10 ^ floor(log10(x));
v = steps(find(steps >= x - 1e-12 * steps(1), 1));
end
