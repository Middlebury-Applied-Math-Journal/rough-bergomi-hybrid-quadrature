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

%% Plot
fig = figure('Position', [100 100 1200 700]);
t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:3
    % Top row: bias
    nexttile(j)
    hold on
    plot(alphaVal, bias_Chol, 'Color', cC, 'LineWidth', 2)
    plot(alphaVal, biasR{j},  'Color', cR, 'LineWidth', 2)
    plot(alphaVal, biasB{j},  'Color', cB, 'LineWidth', 2)
    hold off
    set(gca, 'FontSize', 16)
    title(sprintf('$s = %d$', sVals(j)), 'Interpreter', 'latex', 'FontSize', 18)
    if j == 1, ylabel('Bias', 'Interpreter', 'latex', 'FontSize', 18); end

    % Bottom row: sd
    nexttile(j + 3)
    hold on
    plot(alphaVal, sd_Chol, 'Color', cC, 'LineWidth', 2)
    plot(alphaVal, sdR{j},  'Color', cR, 'LineWidth', 2)
    plot(alphaVal, sdB{j},  'Color', cB, 'LineWidth', 2)
    hold off
    set(gca, 'FontSize', 16)
    if j == 1, ylabel('Standard deviation', 'Interpreter', 'latex', 'FontSize', 16); end
end
lg = legend({'Cholesky', 'Riemann', 'BLP'}, 'Orientation', 'horizontal', 'FontSize', 14);
lg.Layout.Tile = 'south';
xlabel(t, '$\alpha$', 'Interpreter', 'latex', 'FontSize', 16)
title(t, 'Bias and standard deviation vs. \alpha', 'FontSize', 18, 'FontWeight', 'bold')

%% Saving the Figure
exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_alpha.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'bias_sd_vs_alpha.png'), 'Resolution', 300);