%% Plot sample paths for selected alpha values (one figure, 3x1)
% Paths
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Load data
load(fullfile(dataDir, 'vol_path_generation.mat'),'alphaVal', 'n', 'T', 'Y_graph_chol', 'Y_graph_BLP', 'Y_graph_Riemann');
t   = (1:n)' * (T/n);   % time axis

%% Palette
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
mixed   = toRGB({'#5B1A8C', '#29A3F0', '#FF4FA3'});
cB = mixed(1,:);   % BLP: purple
cR = mixed(2,:);   % Riemann: blue
cC = mixed(3,:);   % Cholesky: pink

%% Plot
fig = figure('Position', [100 100 700 900]);
tl  = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(3,1);
for i = 1:3
    ax(i) = nexttile;
    hold on
    plot(t, Y_graph_chol(:,i),    '-', 'Color', cC, 'LineWidth', 1.5)
    plot(t, Y_graph_BLP(:,i),     '-', 'Color', cB, 'LineWidth', 1.0)
    plot(t, Y_graph_Riemann(:,i), '-', 'Color', cR, 'LineWidth', 1.0)
    hold off
    grid on
    box on
    set(gca, 'FontSize', 16)
    ylabel('$Y(t)$', 'Interpreter', 'latex', 'FontSize', 16)
    title(sprintf('$\\alpha = %.2f$', alphaVal(i)), 'Interpreter', 'latex', 'FontSize', 16)
end
linkaxes(ax, 'x')
legend(ax(1), {'Cholesky (exact)', 'BLP hybrid', 'Riemann'}, ...
    'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 14)
xlabel(tl, '$t$', 'Interpreter', 'latex', 'FontSize', 16)
title(tl, 'Sample paths of the driver', 'FontSize', 18, 'FontWeight', 'bold')

%% Save
fname = fullfile(figDir, 'sample_paths_3alpha');
exportgraphics(fig, [fname '.pdf'], 'ContentType', 'vector')
exportgraphics(fig, [fname '.png'], 'Resolution', 300)
savefig(fig, [fname '.fig'])