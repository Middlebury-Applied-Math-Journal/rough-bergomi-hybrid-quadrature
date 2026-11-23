%% Plotting
% Paths (same logic as before; skip if already defined above)
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Load saved results (alphaVal, nSize, T, P, seed, error_BLP, error_Riemann)
load(fullfile(dataDir, 'MC_experiment.mat'));

alphaVals = alphaVal;
s = length(alphaVals);

shade  = linspace(0.35, 1, s);   % dark to light for each alpha
labels = cell(2*s,1);
hR = gobjects(s,1);
hB = gobjects(s,1);

fig = figure;
hold on
for i = 1:s
    cR = [1, 1-shade(i), 1-shade(i)];   % shades of red
    cB = [1-shade(i), 1-shade(i), 1];   % shades of blue
    hR(i) = plot(PVal, error_Riemann(:,i), '--o', 'Color', cR, 'LineWidth', 1.5, 'MarkerFaceColor', cR);
    hB(i) = plot(PVal, error_BLP(:,i),     '-s',  'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    labels{i}   = sprintf('Riemann, $\\alpha = %.2f$', alphaVals(i));
    labels{s+i} = sprintf('BLP, $\\alpha = %.2f$',     alphaVals(i));
end
hold off
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 12)
grid on
box on
xlabel('Number of generated Monte Carlo Paths $P$', 'Interpreter', 'latex')
ylabel('Covariance error ($\infty$-norm)', 'Interpreter', 'latex')
title('Covariance error vs.\ grid size', 'Interpreter', 'latex')
legend([hR; hB], labels, 'Location', 'eastoutside', 'Interpreter', 'latex', 'NumColumns', 2)

% Save figure
exportgraphics(fig, fullfile(figDir, 'covError_vs_PVal.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'covError_vs_PVal.png'), 'Resolution', 300);
