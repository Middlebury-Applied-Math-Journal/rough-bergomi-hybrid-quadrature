%% validation_experiment.m
% Simulates paths for each alpha with BLP, Riemann and Cholesky, computes the
% moment checks, and saves the results to experiment_data/.
scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
addpath(fullfile(rootDir, 'functions'));
dataDir   = fullfile(rootDir, 'experiment_data');
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%% Parameters
alphas = [-0.45, -0.25, -0.05];
n = 1000;
T = 1;
P = 10000;
seed = 22;
k = 1;
stepT = T/n;
t = stepT:stepT:T;
Zraw  = myBrownianNoise(k,n,P,seed);   % same noise for every alpha
names = {'BLP','Riemann','Cholesky'};

nA      = numel(alphas);
relErrs = cell(nA, 3);                 % alpha x method, each n x 1
stats   = zeros(nA, 3, 3);             % alpha x method x [|zm|>2, max|relErr|, ratio to Cholesky]
bands   = zeros(nA, 1);                % max Cholesky error per alpha (MC noise level)

%% Simulate
for a = 1:nA
    alpha = alphas(a);
    H     = alpha + 0.5;
    tv    = t(:).^(2*H);

    covMat_BLP  = myCovBLP(n, T, alpha, k);
    covMat_chol = myCovChol(n, T, alpha);
    [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
    Ypaths_riemann   = myRiemann(n, T, dW, alpha);
    Ypaths_chol      = myCholesky(n, T, dW, covMat_chol);
    Ys = {Ypaths_BLP, Ypaths_riemann, Ypaths_chol};

    for j = 1:3
        Y  = Ys{j};  D = size(Y,2);
        zm = mean(Y,2) ./ sqrt(var(Y,0,2)/D);
        relErrs{a,j}   = (var(Y,0,2) - tv) ./ tv;
        stats(a,j,1:2) = [100*mean(abs(zm)>2), max(abs(relErrs{a,j}))];
    end
    bands(a)     = stats(a,3,2);       % Cholesky is exact
    stats(a,:,3) = stats(a,:,2) / bands(a);

    fprintf('\nalpha = %+.2f (H = %.2f)\n', alpha, H);
    for j = 1:3
        fprintf('%-9s  |zm|>2: %4.1f%%   max|relErr|: %.3f   (x%.1f Cholesky)\n', ...
            names{j}, stats(a,j,:));
    end
    clear Ys Ypaths_BLP Ypaths_riemann Ypaths_chol dW
end

%% Save
save(fullfile(dataDir, 'relvar_error_alphas.mat'), ...
    'alphas','n','T','P','seed','k','t','names','relErrs','stats','bands');
fprintf('\nSaved to %s\n', fullfile(dataDir, 'relvar_error_alphas.mat'));
