%% Plotting
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Load saved results (alphaVal, kVal, error_BLP, ...)
load(fullfile(dataDir, 'cutoff_experiment.mat'));
alphaVals = alphaVal;
s = length(alphaVals);

%% Palette (dark to light for each alpha)
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
purples = toRGB({'#4B0F6B', '#9B4DCA', '#D7B0F2'});   % dark, mid, light
blues   = toRGB({'#0A3D7A', '#1E88E5', '#9CCFF5'});   % dark, mid, light
if s == 1
    palB = purples(1,:);
else
    palB = interp1(linspace(0,1,3), purples, linspace(0,1,s));
end

%% Plot
fig = figure('Position', [100 100 700 650]);
t = tiledlayout(s, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
i0 = find(abs(kVal) < 1e-12, 1);   % index of kappa = 0 (robust to float storage)
for i = 1:s
    nexttile
    cB = palB(i,:);   % BLP: purples
    plot(kVal, error_BLP(:,i), '-s', 'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    hold on
    set(gca, 'FontSize', 16)
    xticks(kVal)
    grid on
    box on
    title(sprintf('$\\alpha = %.2f$', alphaVals(i)), 'Interpreter', 'latex', 'FontSize', 12)
    if i < s, xticklabels([]); end   % x tick labels only on the bottom tile

    % Annotate kappa = 0 (equivalent to the Riemann scheme)
    if ~isempty(i0)
        y0 = error_BLP(i0,i);
        plot(kVal(i0), y0, 'o', 'MarkerSize', 12, 'Color', cB, 'LineWidth', 1.5);
        text(kVal(i0), y0, '   $\ \rightarrow \kappa = 0$: Riemann', ...
            'Interpreter', 'latex', 'FontSize', 14, 'Color', cB, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end
    hold off

    % Pad the axes so the ring and label stay inside the frame
    kMin = min(kVal(:));  kMax = max(kVal(:));
    pad  = 0.05 * max(kMax - kMin, 1);
    xlim([kMin - pad, kMax + pad])
    yMax = max(error_BLP(:,i));
    ax  = gca;
    yLo = min(error_BLP(:,i));  yHi = max(error_BLP(:,i));
    pad = 0.05*(yHi - yLo);
    ylim([yLo - pad, yHi + 4*pad])   % extra room on top for the kappa = 0 label
    ax.YAxis.Exponent = 0;            % full decimals, no x10^n
end
title(t,'Covariance error for different cutoff levels', 'FontSize', 18, 'FontWeight', 'bold')
xlabel(t, 'Cutoff level $\kappa$', 'Interpreter', 'latex', 'FontSize', 16)
ylabel(t, 'Covariance error ($\max$-norm)', 'Interpreter', 'latex', 'FontSize', 16)
%% Saving the figure
exportgraphics(fig, fullfile(figDir, 'covError_vs_cutoff_subplots.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'covError_vs_cutoff_subplots.png'), 'Resolution', 300);