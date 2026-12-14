function [Ypaths_riemann] = myRiemann(n, T, dW, alpha)
% This function file calculates the volatility simulations using the
% Riemann approximation
%
% Inputs: 
%   - n: number of grid points 
%   - T: total time (final time of observation)
%   - dW: Brownian increments calculated from the myBLP.m
%   - alpha: roughness parameter, requires values in (-0.5.0)
% Outputs:
%   - Ypaths_riemann: paths simulated for the Gaussian driver simulated
%   using Riemann

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 4
    error('myRiemann requires n, T, dW, and alpha as inputs.');
end

% Validate Brownian increments against the time grid
if numel(dW) ~=n
    error('dW must contain exactly n Brownian increments.');
end
dW = dW(:);

% Validate the number of grid points and time horizon
if n <= 0 || T <= 0 || n ~= floor(n)
    error('n must be a positive integer and T must be positive.');
end

%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end

%calculate the step size 
stepT = T/n;

% forward time grid
t = stepT:stepT:T;
N = length(t);

%initializing kernel
kernel_riemann = zeros(N,1);

%building the kernels at each grid point
for i=1:N
    kernel_riemann(i) = sqrt(2*alpha+1)*((i*stepT)^alpha);
end  

%calculate the paths using FFT
Ypaths_riemann = myFFT(kernel_riemann, dW);

end 