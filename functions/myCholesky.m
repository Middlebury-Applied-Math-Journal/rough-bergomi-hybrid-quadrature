function [Ypaths_chol] = myCholesky(n, T, dW, covMat_chol)
% This function file calculates the volatility simulations using the
% Cholesky method 
%
% Inputs: 
%   - n: number of grid points 
%   - T: total time (final time of observation)
%   - dW: Brownian increments calculated from the myBLP.m
%   - covMat_chol: covariance matrix calculated using myCovChol.m
% Outputs:
%   - Ypaths_chol: paths simulated for the Gaussian driver simulated
%   using Cholesky method

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 4
    error('myCholesky requires n, T, dW, and covMat_chol as inputs.');
end

%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end

% Cholesky decomposition and path generation
[L, p] = chol(covMat_chol, "lower");
if p ~= 0
    error('choleskyRBergomi:notPD', ...
        'Covariance matrix not positive definite (chol failed at %d).', p);
end

%building the paths

%standardizing the Brownian increments  
Z = dW/sqrt(T/n);

%building the paths
Ypaths_chol = L*Z;

end 