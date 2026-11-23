%% Plot sample paths for selected alpha values (one figure, 3x1)
% Paths
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Load data
load(fullfile(dataDir, 'alpha_experiment.mat'),'alphaVal', 'n', 'T', 'Y_graph_chol', 'Y_graph_BLP', 'Y_graph_Riemann');

t   = (1:n)' * (T/n);   % time axis
idx = [1 3 5];          % alpha = -0.49, -0.29, -0.09

%% Plot
fig = figure('Position', [100 100 700 900]);
tl  = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = gobjects(3,1);
for j = 1:3
    i = idx(j);
    ax(j) = nexttile;
    hold on
    plot(t, Y_graph_chol(:,i),    'g-', 'LineWidth', 1.5)
    plot(t, Y_graph_BLP(:,i),     'b-', 'LineWidth', 1.0)
    plot(t, Y_graph_Riemann(:,i), 'r-', 'LineWidth', 1.0)
    hold off
    grid on
    box on
    ylabel('$Y(t)$', 'Interpreter', 'latex')
    title(sprintf('$\\alpha = %.2f$', alphaVal(i)), 'Interpreter', 'latex')
    set(gca, 'FontSize', 12)
end
linkaxes(ax, 'x')

legend(ax(1), {'Cholesky (exact)', 'BLP hybrid', 'Riemann'}, ...
    'Location', 'best', 'Interpreter', 'latex')
xlabel(tl, '$t$', 'Interpreter', 'latex', 'FontSize', 12)
title(tl, 'Sample paths of the driver', 'Interpreter', 'latex', 'FontSize', 14)

%% Save
fname = fullfile(figDir, 'sample_paths_3alpha');
exportgraphics(fig, [fname '.pdf'], 'ContentType', 'vector')
exportgraphics(fig, [fname '.png'], 'Resolution', 300)
savefig(fig, [fname '.fig'])