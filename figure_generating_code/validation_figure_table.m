%% validation_figures.m
% Loads the output of validation_experiment.m and produces the figure and
% LaTeX table.
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
tabDir    = fullfile(rootDir, 'tables');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(tabDir, 'dir'), mkdir(tabDir); end

load(fullfile(dataDir, 'relvar_error_alphas.mat'));
nA = numel(alphas);

%% Palette
hex2rgb_ = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
toRGB    = @(c) cell2mat(cellfun(hex2rgb_, c(:), 'UniformOutput', false));
mixed    = toRGB({'#5B1A8C', '#29A3F0', '#FF4FA3'});
cB = mixed(1,:);   % BLP: purple
cR = mixed(2,:);   % Riemann: blue
cC = mixed(3,:);   % Cholesky: pink
colors = [cB; cR; cC];   % row order matches names = {'BLP','Riemann','Cholesky'}

%% Figure
figure;
tl = tiledlayout(nA, 3, 'TileSpacing','compact');
for a = 1:nA
    band = bands(a);
    yBC  = 1.2 * max(stats(a,[1 3],2));   % shared y-limit for BLP and Cholesky in this row
    for j = 1:3
        nexttile; hold on
        plot(t, relErrs{a,j}, 'Color', colors(j,:));
        yline([-band band], 'k--');
        yline(0, 'k:');
        if j ~= 2, ylim([-yBC yBC]); end
        if a == 1, title(names{j}); end
        if j == 1, ylabel(sprintf('\\alpha = %.2f', alphas(a))); end
        if a == nA, xlabel('t'); end
    end
end
title(tl, sprintf('Relative variance error (dashed: max Cholesky error), P = %d', P), 'FontSize', 18, 'FontWeight', 'bold');
set(gcf, 'Units','centimeters', 'Position',[2 2 24 18]);
exportgraphics(gcf, fullfile(figDir, 'validation.pdf'), 'ContentType','vector');
exportgraphics(gcf, fullfile(figDir, 'validation.png'), 'Resolution',300);

%% LaTeX table 
fid = fopen(fullfile(tabDir, 'relvar_error_alphas.tex'), 'w');
fprintf(fid, '\\begin{table}[ht]\n\\centering\n');
fprintf(fid, '\\caption{Moment checks for simulated paths ($P = %d$, $n = %d$). ', P, n);
fprintf(fid, 'Cholesky is exact, so its maximum relative error gives the Monte Carlo noise level.}\n');
fprintf(fid, '\\label{tab:relvar_error_alphas}\n');
fprintf(fid, '\\begin{tabular}{llrrr}\n\\toprule\n');
fprintf(fid, '$\\alpha$ & Method & $|z_m|>2$ (\\%%) & max $|\\mathrm{rel.\\ err}|$ & $\\times$ Cholesky \\\\\n\\midrule\n');
for a = 1:nA
    for j = 1:3
        if j == 1, aStr = sprintf('$%.2f$', alphas(a)); else, aStr = ''; end
        fprintf(fid, '%s & %s & %.1f & %.3f & %.1f \\\\\n', aStr, names{j}, squeeze(stats(a,j,:)));
    end
    if a < nA, fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
fclose(fid);
