function [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw)
% This function file calculates the volatility simulations using the
% Cholesky method 
%
% Inputs: 
%   - n: number of grid points 
%   - T: total time (final time of observation)
%   - alpha: roughness parameter, requires values in (-0.5.0)
%   - k: cutoff parameter 
%   - covMat_BLP: covariance matrix calculated using myCovBLP.m
%   - Zraw: raw Brownian noise generated using myBrownianNoise.m
% Outputs:
%   - Ypaths_BLP: paths simulated for the Gaussian driver simulated
%   using BLP algorithm

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 7
    error('myBLP requires n, T, alpha, k, P, covMat_BLP, and Zraw as inputs.');
end

%Validate the size of Zraw
if size(Zraw, 1) ~= n * (k + 1)
    error('Zraw must have n*(k+1) rows.');
end

%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end

%cholesky decomposition of the small covariance matrix 
[L_BLP,p]  = chol(covMat_BLP,"lower");

%make the draws Brownian 
Wall = L_BLP*Zraw;

%reshape
%get the brownians
dW = reshape(Wall(1,:), n,P);

powInt = zeros(n,P,k);

for i=1:k
    powInt(:,:,i)=reshape(Wall(i+1,:), n,P);
end 

% build the optimal b*k and wk
%initialize
bk_opt = zeros(n,1);
wk = zeros(n,1);

for i=1:length(bk_opt)
    bk_opt(i) = (((i^(alpha+1))-(i-1)^(alpha+1))/(alpha+1))^(1/alpha);
    wk(i) = (bk_opt(i)*T/n)^alpha;
end 

%build Ypaths_BLP
% far sum via FFT: zero out the first k weights (handled by the near sum)
wFar = wk;
wFar(1:k) = 0;
farSum = myFFT(wFar, dW);   % n x P

% near sum
nearSum = zeros(n,P);
for m = 1:k
    nearSum(m:n,:) = nearSum(m:n,:) + powInt(1:n-m+1,:,m);
end

%generate the full path
Ypaths_BLP = sqrt(2*alpha+1)*(nearSum + farSum);

end 