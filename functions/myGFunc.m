function G = myGFunc(x, H)
% This is a function that calculated the hypergeometric via the integral
% used for the exact covariance 
%
% Inputs:
%   - x: independent variable
%   - H: the Hurst parameter 
% Outputs:
%   - G: evaluated hypergeometric integral

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 2
    error('myGFunc requires x and H as inputs.');
end

% Validate scalar parameters before evaluating the integral
validateattributes(x, {'numeric'}, {'scalar', 'real', '>', 1});
validateattributes(H, {'numeric'}, {'scalar', 'real', '>', 0, '<', 1});

% gamma = -alpha
gamma = 0.5 - H;  

% calculate the integral
integrand = @(s) 1 ./ ((1 - s).^gamma .* (x - s).^gamma);
G = 2 * H * integral(integrand, 0, 1);

end