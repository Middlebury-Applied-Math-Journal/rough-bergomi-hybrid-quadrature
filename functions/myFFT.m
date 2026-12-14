function Y = myFFT(w, X)
% This function computes the FFT for the discrete convolution 
% Note that this function performs a linear convolution using padding 
%
% Inputs:
%   - w: weights; in our case these will be step wise weights
%   - X: variable for the convolution; in our case these will be the Brownian Increments
% Outputs:
%   - Y: the product of the convolution

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 2
    error('myFFT requires w and X as inputs.');
end


%Validate
validateattributes(w, {'numeric'}, {'vector'}, mfilename, 'w');
validateattributes(X, {'numeric'}, {'2d', 'nonempty'}, mfilename, 'X');

%Checking the sizes
if numel(w) ~= size(X, 1)
    error('w and X must have the same number of rows.');
end

%forcing w into a column
w = w(:);

%get size of X
m  = size(X,1);

%establish the padding 
N2 = 2^nextpow2(2*m);

%Calculate the convolution
Y  = real(ifft(fft(w(:), N2) .* fft(X, N2), [], 1));
Y  = Y(1:m, :); %stack for all columns
end