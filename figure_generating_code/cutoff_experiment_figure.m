%% Plotting
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Load saved results (alphaVal, kVal, error_BLP, ...)
load(fullfile(dataDir, 'cutoff_experiment.mat'));
alphaVals = alphaVal;
s = length(alphaVals);

shade  = linspace(0.35, 1, s);   % dark to light for each alpha
labels = cell(s,1);
hB = gobjects(s,1);

fig = figure;
t = tiledlayout(s, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:s
    nexttile
    cB = [1-shade(i), 1-shade(i), 1];
    plot(kVal, error_BLP(:,i), '-s', 'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    set(gca, 'YScale', 'log', 'FontSize', 12)
    xticks(kVal)
    grid on
    box on
    title(sprintf('$\\alpha = %.2f$', alphaVals(i)), 'Interpreter', 'latex')
    if i < s, xticklabels([]); end   % x tick labels only on the bottom tile
end
xlabel(t, 'Cutoff level $\kappa$', 'Interpreter', 'latex')
ylabel(t, 'Covariance error ($\infty$-norm)', 'Interpreter', 'latex')
title(t, 'BLP covariance error vs.\ cutoff level', 'Interpreter', 'latex')

exportgraphics(fig, fullfile(figDir, 'covError_vs_cutoff_subplots.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'covError_vs_cutoff_subplots.png'), 'Resolution', 300);