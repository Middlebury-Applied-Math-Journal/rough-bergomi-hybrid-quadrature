%% Plotting
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

load(fullfile(dataDir, 'COFexperiment.mat'));

sVals  = [1 2 5];
biasR  = {bias_1_Riemann, bias_2_Riemann, bias_5_Riemann};
biasB  = {bias_1_BLP,     bias_2_BLP,     bias_5_BLP};
sdR    = {sd_1_Riemann,   sd_2_Riemann,   sd_5_Riemann};
sdB    = {sd_1_BLP,       sd_2_BLP,       sd_5_BLP};

fig = figure;
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for j = 1:3
    % Top row: bias
    nexttile(j)
    hold on
    plot(alphaVal, bias_Chol, 'g', 'LineWidth', 2)
    plot(alphaVal, biasR{j}, 'r', 'LineWidth', 2)
    plot(alphaVal, biasB{j},'b', 'LineWidth', 2)
    hold off
    title(sprintf('$s = %d$', sVals(j)), 'Interpreter', 'latex')
    if j == 1, ylabel('Bias', 'Interpreter', 'latex'); end

    % Bottom row: sd
    nexttile(j + 3)
    hold on
    plot(alphaVal, sd_Chol, 'g', 'LineWidth', 2)
    plot(alphaVal, sdR{j},'r', 'LineWidth', 2)
    plot(alphaVal, sdB{j},'b', 'LineWidth', 2)
    hold off
    if j == 1, ylabel('Standard deviation', 'Interpreter', 'latex'); end
end

lg = legend({'Cholesky', 'Riemann', 'BLP'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';

xlabel(t, '$\alpha$', 'Interpreter', 'latex')
title(t, 'Bias and standard deviation vs.\ $\alpha$', 'Interpreter', 'latex')

exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_alpha.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_alpha.png'), 'Resolution', 300);