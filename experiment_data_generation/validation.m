scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
addpath(fullfile(rootDir, 'functions'));
dataDir   = fullfile(rootDir, 'experiment_data');
figDir    = fullfile(rootDir, 'figures');
tabDir    = fullfile(rootDir, 'tables');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(tabDir, 'dir'), mkdir(tabDir); end

%% Parameters
alphas = [-0.45, -0.25, -0.05];
n = 1000;
T = 1;
P = 10000;
seed = 22;
k = 1;
stepT = T/n;
t = stepT:stepT:T;
Zraw   = myBrownianNoise(k,n,P,seed);  % same noise for every alpha
names  = {'BLP','Riemann','Cholesky'};
colors = lines(3);                     % one fixed colour per method
stats  = zeros(numel(alphas), 3, 3);   % alpha x method x [|zm|>2, max|relErr|, ratio to Cholesky]

%% Simulate and plot
figure;
tl = tiledlayout(numel(alphas), 3, 'TileSpacing','compact');
for a = 1:numel(alphas)
    alpha = alphas(a);
    H     = alpha + 0.5;
    tv    = t(:).^(2*H);
    covMat_BLP  = myCovBLP(n, T, alpha, k);
    covMat_chol = myCovChol(n, T, alpha);
    [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
    Ypaths_riemann   = myRiemann(n, T, dW, alpha);
    Ypaths_chol      = myCholesky(n, T, dW, covMat_chol);
    Ys = {Ypaths_BLP, Ypaths_riemann, Ypaths_chol};

    % compute all three first, since the band needs Cholesky
    relErrs = cell(1,3);
    for j = 1:3
        Y  = Ys{j};  D = size(Y,2);
        zm = mean(Y,2) ./ sqrt(var(Y,0,2)/D);
        relErrs{j} = (var(Y,0,2) - tv) ./ tv;
        stats(a,j,1:2) = [100*mean(abs(zm)>2), max(abs(relErrs{j}))];
    end
    band = max(abs(relErrs{3}));               % Cholesky is exact, so this is the MC noise level
    stats(a,:,3) = stats(a,:,2) / band;
    yBC = 1.2 * max(stats(a,[1 3],2));         % shared y-limit for BLP and Cholesky in this row

    for j = 1:3
        nexttile; hold on
        plot(t, relErrs{j}, 'Color', colors(j,:));
        yline([-band band], 'k--');
        yline(0, 'k:');
        if j ~= 2, ylim([-yBC yBC]); end
        if a == 1, title(names{j}); end
        if j == 1, ylabel(sprintf('\\alpha = %.2f', alpha)); end
        if a == numel(alphas), xlabel('t'); end
    end

    fprintf('\nalpha = %+.2f (H = %.2f)\n', alpha, H);
    for j = 1:3
        fprintf('%-9s  |zm|>2: %4.1f%%   max|relErr|: %.3f   (x%.1f Cholesky)\n', ...
            names{j}, stats(a,j,:));
    end
end
title(tl, sprintf('Relative variance error (dashed: max Cholesky error), P = %d', P));

%% Export figure
set(gcf, 'Units','centimeters', 'Position',[2 2 24 18]);
exportgraphics(gcf, fullfile(figDir, 'relvar_error_alphas.pdf'), 'ContentType','vector');
exportgraphics(gcf, fullfile(figDir, 'relvar_error_alphas.png'), 'Resolution',300);

%% Export LaTeX table (requires \usepackage{booktabs})
fid = fopen(fullfile(tabDir, 'relvar_error_alphas.tex'), 'w');
fprintf(fid, '\\begin{table}[ht]\n\\centering\n');
fprintf(fid, '\\caption{Moment checks for simulated paths ($P = %d$, $n = %d$). ', P, n);
fprintf(fid, 'Cholesky is exact, so its maximum relative error gives the Monte Carlo noise level.}\n');
fprintf(fid, '\\label{tab:relvar_error_alphas}\n');
fprintf(fid, '\\begin{tabular}{llrrr}\n\\toprule\n');
fprintf(fid, '$\\alpha$ & Method & $|z_m|>2$ (\\%%) & max $|\\mathrm{rel.\\ err}|$ & $\\times$ Cholesky \\\\\n\\midrule\n');
for a = 1:numel(alphas)
    for j = 1:3
        if j == 1, aStr = sprintf('$%.2f$', alphas(a)); else, aStr = ''; end
        fprintf(fid, '%s & %s & %.1f & %.3f & %.1f \\\\\n', aStr, names{j}, squeeze(stats(a,j,:)));
    end
    if a < numel(alphas), fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
fclose(fid);