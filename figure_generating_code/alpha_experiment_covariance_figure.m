%% Plot covariance error vs alpha
% Paths
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Load data
load(fullfile(dataDir, 'alpha_conv_experiment.mat'),'alphaVal', 'error_Riemann', 'error_BLP');

%% Covariance error vs alpha
fig = figure;
hold on
plot(alphaVal, error_Riemann, 'r--o', 'LineWidth', 1.5, 'MarkerFaceColor', 'r')
plot(alphaVal, error_BLP,     'b-s',  'LineWidth', 1.5, 'MarkerFaceColor', 'b')
hold off
grid on
box on
xlabel('$\alpha$', 'Interpreter', 'latex')
ylabel('Covariance error (max norm)', 'Interpreter', 'latex')
title('Covariance error vs.\ roughness', 'Interpreter', 'latex')
legend({'Riemann', 'BLP hybrid'}, 'Location', 'best', 'Interpreter', 'latex')
set(gca, 'FontSize', 12)

%% Save figure
fname = fullfile(figDir, 'cov_error_vs_alpha');
exportgraphics(fig, [fname '.pdf'], 'ContentType', 'vector')
exportgraphics(fig, [fname '.png'], 'Resolution', 300)
savefig(fig, [fname '.fig'])