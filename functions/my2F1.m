function F = my2F1(alpha, x)
% This function evaluates 2F1(-alpha, 1, alpha+2, x) via Euler's integral representation.
% Valid for alpha > -1 (so that c - b = alpha + 1 > 0) and x < 1.
% This function is used to build the exact near field covariance matrix for
% the BLP algorithm 
% 
% Inputs: 
%   - alpha: roughness parameter, valid for values in (-0.5, 0)
%   -    x: independent variable
% Outputs:
%   - F: the evaluation of the function 

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 2
    error('my2F1 requires alpha and x as inputs.');
end

%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end

integrand = @(t) (1 - t).^alpha .* (1 - x.*t).^alpha;
F = (alpha + 1) * integral(integrand, 0, 1);
end