function a = myCOF(Y)
% This function calculates the Change of frequency measure for simulated
% rBergomi paths 
% Inputs:
%   - Y: simulated paths 
% Outputs: 
%   - a: COF measure

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 3
    error('myCOF requires Y as an input.');
end


%Ensure size is big enough
if size(Y, 1) < 5
    error('Y must contain at least 5 time points.');
end

% Validate that Y contains numeric path data.
if ~isnumeric(Y) || ~ismatrix(Y)
    error('Y must be a numeric matrix.');
end

% Y: m x P, row k = Y(k/m). One estimate per path.
d1 = Y(3:end,:) - 2*Y(2:end-1,:) + Y(1:end-2,:);   % lag 1
d2 = Y(5:end,:) - 2*Y(3:end-2,:) + Y(1:end-4,:);   % lag 2

%Calculate the COF
a  = log(sum(d2.^2,1) ./ sum(d1.^2,1)) / (2*log(2)) - 1/2;
end