%% Plotting
% Paths (same logic as before; skip if already defined above)
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% Load saved results (alphaVal, nSize, T, P, seed, error_BLP, error_Riemann)
load(fullfile(dataDir, 'timing_experiment_400_2000.mat'));

%% Define Total timings and trim the warmup 
nSize=nSize(:);
nSize = nSize(2:end);
time_BLP_total = time_BLP(2:end,:)+time_BLPSetup(2:end,:);
time_Chol_total = time_Chol(2:end,:)+time_CholSetup(2:end,:);
time_Riemann= time_Riemann(2:end,:);

alphaVals = alphaVal;
s = length(alphaVals);

%% Palettes (dark to light for each alpha)
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
purples = toRGB({'#4B0F6B', '#9B4DCA', '#D7B0F2'});   % dark, mid, light
blues   = toRGB({'#0A3D7A', '#1E88E5', '#9CCFF5'});   % dark, mid, light
pinks = toRGB({'#7A0F35', '#EE4E6B', '#F7B3C2'});   % dark, mid, light
% Stretch to s colors in case there aren't exactly 3 alphas
if s == 1
    palB = purples(1,:);  palR = blues(1,:); palC=pinks(1,:);
else
    palB = interp1(linspace(0,1,3), purples, linspace(0,1,s));
    palR = interp1(linspace(0,1,3), blues,   linspace(0,1,s));
    palC = interp1(linspace(0,1,3), pinks,   linspace(0,1,s));
end

%% Plot
labels = cell(3*s,1);
hR = gobjects(s,1);
hB = gobjects(s,1);
hC = gobjects(s,1);
fig = figure;
hold on
for i = 1:s
    cR = palR(i,:);   % Riemann: blues
    cB = palB(i,:);   % BLP: purples
    cC = palC(i,:);   % Cholesky: pinks
    hR(i) = plot(nSize, time_Riemann(:,i),    '--o', 'Color', cR, 'LineWidth', 1.5, 'MarkerFaceColor', cR);
    hB(i) = plot(nSize, time_BLP_total(:,i),  '-s',  'Color', cB, 'LineWidth', 1.5, 'MarkerFaceColor', cB);
    hC(i) = plot(nSize, time_Chol_total(:,i), '-.^', 'Color', cC, 'LineWidth', 1.5, 'MarkerFaceColor', cC);
    labels{i}     = sprintf('Riemann, $\\alpha = %.2f$',  alphaVals(i));
    labels{s+i}   = sprintf('BLP, $\\alpha = %.2f$',      alphaVals(i));
    labels{2*s+i} = sprintf('Cholesky, $\\alpha = %.2f$', alphaVals(i));
end

%% Value labels for the roughest volatility (most negative alpha)
[~, iR] = min(alphaVals);
cols  = [palR(iR,:); palB(iR,:); palC(iR,:)];
times = [time_Riemann(:,iR), time_BLP_total(:,iR), time_Chol_total(:,iR)];
[~, i1000] = min(abs(nSize - 1000));
for j = [i1000, numel(nSize)]
    for k = 1:3
        text(nSize(j), times(j,k)*1.15, sprintf('%.3g', times(j,k)), ...
            'Color', cols(k,:), 'FontSize', 14, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
hold off

set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 12)

% Pad the axes so the labels stay inside the frame (multiplicative, since log scale)
allT = [time_Riemann(:); time_BLP_total(:); time_Chol_total(:)];
xlim([nSize(1)/1.1, nSize(end)*1.1])
ylim([min(allT)/1.5, max(allT)*4])   % extra top room for labels and legend

grid on
box on
xlabel('Number of grid points $n$', 'FontSize', 24,'Interpreter', 'latex')
ylabel('Time of Computation (in seconds)', 'FontSize', 24,'Interpreter', 'latex')
title('Total time of computation vs. grid size', 'FontSize', 26, 'FontWeight', 'bold')
legend([hR; hB; hC], labels, 'FontSize', 22,'Location', 'northwest', 'Interpreter', 'latex', 'NumColumns', 3)

% Save figure
exportgraphics(fig, fullfile(figDir, 'timing_vs_n.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(figDir, 'timing_vs_n.png'), 'Resolution', 300);