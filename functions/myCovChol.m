function [covMat_chol] = myCovChol(n, T, alpha)
% This function is used to calculate the exact covariance matrix for the
% rBergomi model
%
% Inputs: 
%   - n: number of grid points 
%   - T: total time (final time of observation)
%   - alpha: roughness parameter, requires values in (-0.5.0)
% Outputs:
%   - covMat_chol: the exact matrix for the whole grid of the rBergomi
%   model

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 3
    error('myCovChol requires n, T, and alpha as inputs.');
end

% Validate the time horizon before computing the grid spacing
validateattributes(T, {'numeric'}, {'scalar', 'real', 'positive'});

% Validate model parameters before constructing the covariance matrix
validateattributes(alpha, {'numeric'}, {'scalar', '>', -0.5, '<', 0});
validateattributes(n, {'numeric'}, {'scalar', 'integer', 'positive'});

%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end

%calculate the Hurst parameter
H     = alpha + 0.5;

%calculate the grid 
stepT = T/n;

% forward time grid
t = stepT:stepT:T;
N = length(t);

% build the covariance matrix
covMat_chol = zeros(N,N);
for i = 1:N
    for j = 1:N
        u = min(t(i), t(j));
        v = max(t(i), t(j));
        if u == v
            covMat_chol(i,j) = t(i)^(2*H);
        else
            x = v/u;
            G = myGFunc(x, H);
            covMat_chol(i,j) = (u^(2*H))*G;
        end
    end
end