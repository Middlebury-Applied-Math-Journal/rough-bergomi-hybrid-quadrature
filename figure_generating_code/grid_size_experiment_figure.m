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

%% Palettes (dark to light for each alpha)
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
purples = toRGB({'#4B0F6B', '#9B4DCA', '#D7B0F2'});   % dark, mid, light
blues   = toRGB({'#0A3D7A', '#1E88E5', '#9CCFF5'});   % dark, mid, light
% Stretch to s colors in case there aren't exactly 3 alphas
if s == 1
    palB = purples(1,:);  palR = blues(1,:);
else
    palB = interp1(linspace(0,1,3), purples, linspace(0,1,s));
    palR = interp1(linspace(0,1,3), blues,   linspace(0,1,s));
end

%% Plot
tol = 0.1;
labels = cell(2*s,1);
hR = gobjects(s,1);
hB = gobjects(s,1);
fig = figure;
hold on
for i = 1:s
    cR = palR(i,:);   % Riemann: blues
    cB = palB(i,:);   % BLP: purples
    hR(i) = plot(nSize, error_Riemann(:,i), '--o', 'Color', cR, 'LineWidth', 1.5, 'MarkerFaceColor', cR);
    hB(i) = plot(nSize, error_BLP(:,i),     '-s',  'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    labels{i}   = sprintf('Riemann, $\\alpha = %.2f$', alphaVals(i));
    labels{s+i} = sprintf('BLP, $\\alpha = %.2f$',     alphaVals(i));
end
yline(tol, '-', 'Tolerance error', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
    'LabelHorizontalAlignment', 'left', 'Interpreter', 'latex', 'FontSize', 14);
hold off
set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 16)
grid on
box on
xlabel('Grid size $n$', 'Interpreter', 'latex', 'FontSize', 24)
ylabel('Covariance error (max-norm)', 'Interpreter', 'latex', 'FontSize', 24)
title('Covariance error vs. grid size', 'FontSize', 26, 'FontWeight', 'bold')
legend([hR; hB], labels, 'Location', 'southwest', 'Interpreter', 'latex', ...
    'NumColumns', 2, 'FontSize', 20)
%% Save figure
exportgraphics(fig, fullfile(figDir, 'covError_vs_gridsize_n.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'covError_vs_gridsize_n.png'), 'Resolution', 300);

