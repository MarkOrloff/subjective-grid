% Step 11: ROI statistics computed in MATLAB, and Figs 4C and 4D.
%
% What it does: from each participant's ROI estimates, computes the mean beta (95% CI) and Cohen's d (95% CI) of the
% value-difference and grid-like codes in the a priori ROIs, tests the subjective against the objective
% value-difference code in the value ROIs, and compares the subjective and objective positional codes (RSA) in each
% participant's own top 33% of voxels: across all participants, and between the low- and high-distortion groups
% (distortion = mean of the min-max normalized |1 - alpha| and |1 - rho|; the median participant is left out, giving
% 17 vs 17). Value-difference and grid-like codes are whole-ROI means. Files are matched by subject ID.
%
% Inputs:  results/group/<analysis>/<roi>.mat (ROIall, voxels x subjects; subIDs), results/models/parameters.csv
% Outputs: results/stats/step11_roi_stats.csv (one row per number, with the figure or section it belongs to),
%          results/figures/fig4C_rsa_objective_vs_subjective.pdf, results/figures/fig4D_rsa_distortion_groups.pdf
% Paper:   Figs. 4C-D; the value and grid ROI means, CIs and effect sizes and the subjective vs objective
%          value-difference test (Results); the number of voxels kept per participant (Methods).
% Run in MATLAB from any folder: run('step11_roi_stats.m') (paths are relative to this file).
% Needs the Statistics and Machine Learning Toolbox.

root = fileparts(mfilename('fullpath'));
groupDir = fullfile(root, 'results', 'group');
[~, ~] = mkdir(fullfile(root, 'results', 'stats'));
[~, ~] = mkdir(fullfile(root, 'results', 'figures'));
stats = table();

%% Mean beta and Cohen's d in the a priori ROIs (Figs. 1D and 3A)
% Two-sided 95% CI of the mean, and Cohen's d with the small-sample correction and its exact 95% CI (meanEffectSize).
effectRois = {'Fig. 1D', 'value_objective', 'vmPFC_rostral'; 'Fig. 1D', 'value_subjective', 'vmPFC_rostral'; ...
              'Fig. 1D', 'value_objective', 'PCC_ventral'; 'Fig. 1D', 'value_subjective', 'PCC_ventral'; ...
              'Fig. 3A', 'grid_subjective', 'funcEC_R'; 'Fig. 3A', 'grid_subjective', 'funcmPFC'};
for i = 1:size(effectRois, 1)
    T = roiTable(groupDir, effectRois{i, 2}, effectRois{i, 3}, 1, 'beta');
    [~, ~, ci] = ttest(T.beta);
    effect = meanEffectSize(T.beta, 'Effect', 'cohen');
    stats = [stats; statRows(effectRois{i, 1}, [effectRois{i, 2} ': mean beta (95% CI), Cohen''s d (95% CI)'], ...
        effectRois{i, 3}, {'n'; 'mean'; 'ci_low'; 'ci_high'; 'd'; 'd_ci_low'; 'd_ci_high'}, ...
        [height(T); mean(T.beta); ci(:); effect.Effect; effect.ConfidenceIntervals(:)])]; %#ok<AGROW>
end

%% Subjective vs objective value-difference code in the value ROIs
% Paired t-test, one-sided for subjective > objective.
valueRois = {'vmPFC_caudal', 'vmPFC_rostral', 'PCC_ventral', 'PCC_dorsal'};
for i = 1:numel(valueRois)
    T = innerjoin(roiTable(groupDir, 'value_objective', valueRois{i}, 1, 'objective'), ...
                  roiTable(groupDir, 'value_subjective', valueRois{i}, 1, 'subjective'));
    [~, p, ~, st] = ttest(T.subjective, T.objective, 'Tail', 'right');
    stats = [stats; statRows('Results', 'value-difference code, subjective > objective (paired t, one-sided)', ...
        valueRois{i}, {'n'; 't'; 'df'; 'p'}, [height(T); st.tstat; st.df; p])]; %#ok<AGROW>
end

%% Positional code in each participant's top 33% of voxels, per map
rsaRois = {'anatEC_L', 'anatEC_R', 'anatmPFC'};
rsa = cell(size(rsaRois));
for i = 1:numel(rsaRois)
    [objective, nKeep] = roiTable(groupDir, 'rsa_objective', rsaRois{i}, 0.33, 'objective');
    rsa{i} = innerjoin(objective, roiTable(groupDir, 'rsa_subjective', rsaRois{i}, 0.33, 'subjective'));
    stats = [stats; statRows('Methods', 'voxels kept per participant and map (top 33%)', rsaRois{i}, ...
        {'voxels_kept'}, nKeep)]; %#ok<AGROW>
end

%% Low- and high-distortion groups
% Ranked by distortion over the RSA participants; the 17 least and the 17 most distorted, the median one left out.
params = readtable(fullfile(root, 'results', 'models', 'parameters.csv'));
params.subject = erase(string(params.subject), "sub-");
subjects = rsa{1}.subject;
[~, row] = ismember(subjects, params.subject);
minMax = @(x) (x - min(x)) / (max(x) - min(x));
distortion = (minMax(abs(1 - params.alpha(row))) + minMax(abs(1 - params.rho(row)))) / 2;
[~, ranked] = sort(distortion);
lowSubjects = subjects(ranked(1:17));
highSubjects = subjects(ranked(19:35));

%% Fig 4C: subjective vs objective positional code. Fig 4D: that difference between distortion groups.
% Fig 4C: paired t-test, one-sided for subjective > objective, with Cohen's d_z (mean / SD of the differences).
% Fig 4D: two-sample t-test (equal variances) of subjective - objective, one-sided for high > low distortion, with the
% small-sample corrected Cohen's d (meanEffectSize).
for i = 1:numel(rsaRois)
    difference = rsa{i}.subjective - rsa{i}.objective;
    [~, p, ~, st] = ttest(rsa{i}.subjective, rsa{i}.objective, 'Tail', 'right');
    dz = mean(difference) / std(difference);
    stats = [stats; statRows('Fig. 4C', 'positional code, subjective > objective (paired t, one-sided)', rsaRois{i}, ...
        {'n'; 't'; 'df'; 'p'; 'd'}, [height(rsa{i}); st.tstat; st.df; p; dz])]; %#ok<AGROW>
    low = difference(ismember(rsa{i}.subject, lowSubjects));
    high = difference(ismember(rsa{i}.subject, highSubjects));
    [~, p, ~, st] = ttest2(high, low, 'Tail', 'right');
    effect = meanEffectSize(high, low, 'Effect', 'cohen');
    stats = [stats; statRows('Fig. 4D', ...
        'subjective - objective positional code, high > low distortion (two-sample t, one-sided)', rsaRois{i}, ...
        {'n_low'; 'n_high'; 't'; 'df'; 'p'; 'd'; 'd_ci_low'; 'd_ci_high'}, ...
        [numel(low); numel(high); st.tstat; st.df; p; effect.Effect; effect.ConfidenceIntervals(:)])]; %#ok<AGROW>
end
writetable(stats, fullfile(root, 'results', 'stats', 'step11_roi_stats.csv'));

%% Figs 4C and 4D
objectiveColor = [0.9451 0.6314 0.4941];
subjectiveColor = [0.0314 0.8510 0.6039];
lowColor = [43 61 65] / 255;
highColor = [10 129 209] / 255;
xPairs = [1 1.3; 2.3 2.6; 3.6 3.9];   % one row of x positions per ROI
jitter = 0.075;

% Fig 4C: objective and subjective positional code of each participant (grey lines), mean +/- s.e.m.
fig4C = figure('Position', [200 100 700 450]);
hold on
plot([0 5], [0 0], 'k', 'LineWidth', 1)
for i = 1:numel(rsaRois)
    codes = [rsa{i}.objective rsa{i}.subjective];
    n = size(codes, 1);
    x = xPairs(i, :) + (rand(n, 2) - 0.5) * jitter;
    plot(x', codes', 'Color', [0.7 0.7 0.7], 'LineWidth', 2)
    scatter(x(:, 1), codes(:, 1), 160, objectiveColor, 'filled', 'MarkerEdgeColor', 'k')
    scatter(x(:, 2), codes(:, 2), 160, subjectiveColor, 'filled', 'MarkerEdgeColor', 'k')
    errorbar(xPairs(i, :), mean(codes), std(codes) / sqrt(n), 'k', 'LineStyle', 'none', 'LineWidth', 3, 'CapSize', 0)
end
ylabel('positional code representation')
formatAxes(gca, xPairs)
exportgraphics(fig4C, fullfile(root, 'results', 'figures', 'fig4C_rsa_objective_vs_subjective.pdf'), ...
    'ContentType', 'vector')

% Fig 4D: subjective - objective positional code by distortion group, mean +/- s.e.m.
fig4D = figure('Position', [200 100 700 450]);
hold on
plot([0 5], [0 0], 'k', 'LineWidth', 1)
allDifferences = [];
for i = 1:numel(rsaRois)
    difference = rsa{i}.subjective - rsa{i}.objective;
    allDifferences = [allDifferences; difference]; %#ok<AGROW>
    low = difference(ismember(rsa{i}.subject, lowSubjects));
    high = difference(ismember(rsa{i}.subject, highSubjects));
    scatter(xPairs(i, 1) + (rand(numel(low), 1) - 0.5) * jitter, low, 160, lowColor, 'filled', 'MarkerEdgeColor', 'k')
    scatter(xPairs(i, 2) + (rand(numel(high), 1) - 0.5) * jitter, high, 160, highColor, 'filled', ...
        'MarkerEdgeColor', 'k')
    errorbar(xPairs(i, :), [mean(low) mean(high)], [std(low) / sqrt(numel(low)) std(high) / sqrt(numel(high))], ...
        'k', 'LineStyle', 'none', 'LineWidth', 3, 'CapSize', 0)
end
ylabel({'subjective - objective'; 'positional code representation'})
formatAxes(gca, xPairs)
ylim([min(allDifferences) max(allDifferences)])
exportgraphics(fig4D, fullfile(root, 'results', 'figures', 'fig4D_rsa_distortion_groups.pdf'), 'ContentType', 'vector')

function [T, nKeep] = roiTable(groupDir, analysis, roi, topFraction, name)
% One estimate per participant: the mean over the participant's own top fraction of the ROI's voxels (all voxels when
% topFraction = 1), ranked separately for every participant and map, missing voxels last and ignored.
S = load(fullfile(groupDir, analysis, [roi '.mat']), 'ROIall', 'subIDs');
nKeep = floor(size(S.ROIall, 1) * topFraction);
sorted = sort(S.ROIall, 1, 'descend', 'MissingPlacement', 'last');
T = table(erase(string(S.subIDs(:)), "sub-"), mean(sorted(1:nKeep, :), 1, 'omitnan')', ...
    'VariableNames', {'subject', name});
end

function T = statRows(paper, test, roi, quantity, value)
% Rows of the statistics table, one per number.
n = numel(value);
T = table(repmat({paper}, n, 1), repmat({test}, n, 1), repmat({roi}, n, 1), quantity(:), value(:), ...
    'VariableNames', {'paper', 'test', 'roi', 'quantity', 'value'});
end

function formatAxes(ax, xPairs)
% ROI names under each pair of columns.
set(ax, 'XTick', mean(xPairs, 2), 'XTickLabel', {'left EC', 'right EC', 'mPFC'}, 'TickLength', [0 0], 'FontSize', 14)
ax.XAxis.Color = 'w';
ax.XAxis.TickLabelColor = 'k';
xlim(ax, [0.5 4.4])
axis(ax, 'square')
end
