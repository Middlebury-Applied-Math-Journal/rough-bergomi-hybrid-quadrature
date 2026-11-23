%% Plotting
% Paths (same logic as before; skip if already defined above)
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Load saved results (alphaVal, nSize, T, P, seed, error_BLP, error_Riemann)
load(fullfile(dataDir, 'grid_size_experiment_100_2000.mat'));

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
    hR(i) = plot(nSize, error_Riemann(:,i), '--o', 'Color', cR, 'LineWidth', 1.5, 'MarkerFaceColor', cR);
    hB(i) = plot(nSize, error_BLP(:,i),     '-s',  'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    labels{i}   = sprintf('Riemann, $\\alpha = %.2f$', alphaVals(i));
    labels{s+i} = sprintf('BLP, $\\alpha = %.2f$',     alphaVals(i));
end
hold off
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 12)
grid on
box on
xlabel('Grid size $n$', 'Interpreter', 'latex')
ylabel('Covariance error ($\infty$-norm)', 'Interpreter', 'latex')
title('Covariance error vs.\ grid size', 'Interpreter', 'latex')
legend([hR; hB], labels, 'Location', 'eastoutside', 'Interpreter', 'latex', 'NumColumns', 2)

% Save figure
exportgraphics(fig, fullfile(figDir, 'covError_vs_gridsize_n.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'covError_vs_gridsize_n.png'), 'Resolution', 300);

% one slope per column
slopes = zeros(s,1);
for i = 1:s
    p = polyfit(log(nSize(:)), log(error_BLP(:,i)), 1);
    slopes(i) = p(1);
end