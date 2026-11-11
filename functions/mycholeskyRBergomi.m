function [Ypaths, covMat, L] = mycholeskyRBergomi(alpha, n, T, P, dW, doSave)
% choleskyRBergomi  Exact Cholesky simulation of the rough Bergomi driver.
%   [Ypaths, covMat, L] = choleskyRBergomi(alpha, n, T, P, seed, doSave)
%   alpha  : roughness index (H = alpha + 0.5)
%   n      : number of grid points
%   T      : time horizon
%   P      : number of paths
%   dW     : brownian increments generated within the BLP
%   doSave : logical, save covariance and paths to .mat files (optional, default false)

%make the non save a default
if nargin < 6 || isempty(doSave)
    doSave = false;
end

H     = alpha + 0.5;
stepT = T/n;

% forward time grid
t = stepT:stepT:T;
N = length(t);

% build the covariance matrix
covMat = zeros(N,N);
for i = 1:N
    for j = 1:N
        u = min(t(i), t(j));
        v = max(t(i), t(j));
        if u == v
            covMat(i,j) = t(i)^(2*H);
        else
            x = v/u;
            G = myGFunc(x, H);
            covMat(i,j) = (u^(2*H))*G;
        end
    end
end

% Cholesky decomposition and path generation
[L, p] = chol(covMat, "lower");
if p ~= 0
    error('choleskyRBergomi:notPD', ...
        'Covariance matrix not positive definite (chol failed at %d).', p);
end

%building the paths

%standarizing the brownian increments  
Z = dW/sqrt(T/n);

%building the paths
Ypaths = L*Z;

% exporting the cholesky benchmark
if doSave
    fname = sprintf('cov_alpha%g_n%d_T%g.mat', alpha, n, T);
    save(fname, 'covMat', 'L', 'H', 'n', 'T', 'alpha', '-v7.3');

    fname_paths = sprintf('ypaths_chol_alpha%g_n%d_T%g_P%d.mat', alpha, n, T, P);
    save(fname_paths, 'Ypaths', 'alpha', 'n', 'T', 'P', 'H', '-v7.3');
end
end