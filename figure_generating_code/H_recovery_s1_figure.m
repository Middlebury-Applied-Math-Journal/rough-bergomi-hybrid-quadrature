%% Plotting
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
load(fullfile(dataDir, 'COFexperiment.mat'));

%% Palette
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
mixed   = toRGB({'#5B1A8C', '#29A3F0', '#FF4FA3'});
cB = mixed(1,:);   % BLP: purple
cR = mixed(2,:);   % Riemann: blue
cC = mixed(3,:);   % Cholesky: pink

%% Data
sVals  = [1 2 5];
biasR  = {bias_1_Riemann, bias_2_Riemann, bias_5_Riemann};
biasB  = {bias_1_BLP,     bias_2_BLP,     bias_5_BLP};
sdR    = {sd_1_Riemann,   sd_2_Riemann,   sd_5_Riemann};
sdB    = {sd_1_BLP,       sd_2_BLP,       sd_5_BLP};

%% Plot (s = 1 only, vs. Hurst parameter)
j = find(sVals == 1);          % index of s = 1
H = alphaVal + 0.5;            % Hurst parameter

fig = figure('Position', [100 100 700 700]);
t = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
% Left: bias
nexttile
hold on
plot(H, bias_Chol, 'Color', cC, 'LineWidth', 2)
plot(H, biasR{j},  'Color', cR, 'LineWidth', 2)
plot(H, biasB{j},  'Color', cB, 'LineWidth', 2)
hold off
set(gca, 'FontSize', 16)
title('Bias', 'Interpreter', 'latex', 'FontSize', 14)

% Right: sd
nexttile
hold on
plot(H, sd_Chol, 'Color', cC, 'LineWidth', 2)
plot(H, sdR{j},  'Color', cR, 'LineWidth', 2)
plot(H, sdB{j},  'Color', cB, 'LineWidth', 2)
hold off
set(gca, 'FontSize', 16)
title('Standard deviation', 'Interpreter', 'latex', 'FontSize', 14)

lg = legend({'Cholesky', 'Riemann', 'BLP'}, 'Orientation', 'horizontal', 'FontSize', 14);
lg.Layout.Tile = 'south';
xlabel(t, '$H$', 'Interpreter', 'latex', 'FontSize', 16)
title(t, 'Bias and standard deviation vs. H (s = 1)', 'FontSize', 18, 'FontWeight', 'bold')

%% Saving the Figure
exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_H_s1.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_H_s1.png'), 'Resolution', 300);