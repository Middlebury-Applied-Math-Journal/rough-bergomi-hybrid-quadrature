  %% Plot covariance error vs alpha
% Paths
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Load data
load(fullfile(dataDir, 'alpha_conv_experiment.mat'),'alphaVal', 'error_Riemann', 'error_BLP');

%% Palette
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
mixed   = toRGB({'#5B1A8C', '#29A3F0', '#FF4FA3'});
cR = mixed(2,:);   % Riemann: blue
cB = mixed(1,:);   % BLP: purple

%% Tolerance crossings
tol = 0.1;
aR = interp1(error_Riemann, alphaVal, tol);
aB = interp1(error_BLP,     alphaVal, tol);
fprintf('Riemann crosses tolerance at alpha = %.4f\n', aR);
fprintf('BLP crosses tolerance at alpha     = %.4f\n', aB);

%% Covariance error vs alpha
fig = figure;
hold on
hR = plot(alphaVal, error_Riemann, '--o', 'Color', cR, 'LineWidth', 1.5, 'MarkerFaceColor', cR);
hB = plot(alphaVal, error_BLP,     '-s',  'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
yline(tol, '-', 'Tolerance error', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
    'LabelHorizontalAlignment', 'left', 'Interpreter', 'latex', 'FontSize', 14);
if ~isnan(aR)
    plot(aR, tol, 'p', 'Color', 'r', 'MarkerFaceColor', 'r', 'MarkerSize', 12);
    text(aR, tol, sprintf('  $\\alpha = %.2f$', aR), 'Color', 'r', ...
        'Interpreter', 'latex', 'FontSize', 16, 'VerticalAlignment', 'bottom');
end
if ~isnan(aB)
    plot(aB, tol, 'p', 'Color', 'r', 'MarkerFaceColor', 'r', 'MarkerSize', 12);
    text(aB, tol, sprintf('  $\\alpha = %.2f$', aB), 'Color', 'r', ...
        'Interpreter', 'latex', 'FontSize', 16, 'VerticalAlignment', 'top');
end
hold off
grid on
box on
set(gca, 'FontSize', 16)
xlabel('$\alpha$', 'Interpreter', 'latex', 'FontSize', 24)
ylabel('Covariance error (max norm)', 'Interpreter', 'latex', 'FontSize', 24)
title('Covariance error vs. roughness', 'FontSize', 26, 'FontWeight', 'bold')
legend([hR hB], {'Riemann', 'BLP hybrid'}, 'Location', 'best', 'Interpreter', 'latex', 'FontSize', 22)

%% Save figure
fname = fullfile(figDir, 'cov_error_vs_alpha');
exportgraphics(fig, [fname '.pdf'], 'ContentType', 'vector')
exportgraphics(fig, [fname '.png'], 'Resolution', 300)
