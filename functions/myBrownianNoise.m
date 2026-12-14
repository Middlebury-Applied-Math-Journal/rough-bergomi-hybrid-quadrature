function [Zraw] = myBrownianNoise(k, n, P, seed)
% This function generated the random numbers used to build the Brownian
% noise 
% Inputs:
%   - k: cutoff parameter
%   - n: number of grid points 
%   - P: number of paths that have to be generated
%   - seed: number to set the common numbers 

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 4
    error('myBrownianNoise requires k, n, P, and seed as inputs.');
end


% Validations
% set seed to 0 is seed not included 
if nargin < 4
    seed = 0;
end

%validate format of variables 
validateattributes(k, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
validateattributes(n, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(P, {'numeric'}, {'scalar', 'integer', 'positive'});

% Row 1 -> Brownian increments, rows 2..k+1 -> power-kernel integrals.
% Row r always uses substream r, so it is identical for every k.

%initiate the matrix
Zraw = zeros(k+1, n*P);

%set seed
stream = RandStream('mrg32k3a', 'Seed', seed);

%draw random numbers using normal distribution
for r = 1:k+1
    stream.Substream = r;
    Zraw(r,:) = randn(stream, 1, n*P);
end
end