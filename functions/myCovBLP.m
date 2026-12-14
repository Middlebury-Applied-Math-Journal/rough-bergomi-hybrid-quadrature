function [covMat_BLP] = myCovBLP(n, T, alpha, k)
% This function is used to calculate the covariance matrix for the
% exact part of the BLP algorithm
%
% Inputs: 
%   - n: number of grid points 
%   - T: total time (final time of observation)
%   - alpha: roughness parameter, requires values in (-0.5.0)
%   - k: cutoff parameter
% Outputs:
%   - covMat_chol: the exact matrix for the whole grid of the rBergomi
%   model

% Validate required inputs before constructing the Riemann approximation
if nargin ~= 4
    error('myCovBLP requires n, T, alpha, and k as inputs.');
end


% Validate the time horizon before computing the grid spacing
validateattributes(T, {'numeric'}, {'scalar', 'real', 'positive'});

% Validate model parameters before constructing the covariance matrix
validateattributes(alpha, {'numeric'}, {'scalar', '>', -0.5, '<', 0});
validateattributes(n, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(k, {'numeric'}, {'scalar', 'integer', 'positive'});


%Validate the roughness parameter 
if alpha<=-0.5
    error('The roughness parameter alpha must be greater than -0.5.');
end


%build a covariance matrix that we will use for the near field and the
%Brownian increments 
covMat_BLP = zeros(k+1,k+1);

covMat_BLP(1,1) = T/n;

%first row and column building
for i=2:k+1
    covMat_BLP(1,i) = ((((i-1)^(alpha+1))-((i-2)^(alpha+1)))/(alpha+1))*((T/n)^(alpha+1));
    covMat_BLP(i,1) = ((((i-1)^(alpha+1))-((i-2)^(alpha+1)))/(alpha+1))*((T/n)^(alpha+1));
end 

%other inputs
for i = 2:k+1
    for j = i:k+1                
        if i == j %diagonal entries
            covMat_BLP(i,j) = (((i-1)^(2*alpha+1) - (i-2)^(2*alpha+1))/(2*alpha+1)) * (T/n)^(2*alpha+1);
        else %off diagonal entries
            covMat_BLP(i,j) = (1/((alpha+1)*(n/T)^(2*alpha+1))) * ...
                ( (i-1)^(alpha+1) * (j-1)^alpha * my2F1(alpha, (i-1)/(j-1)) ...
                - (i-2)^(alpha+1) * (j-2)^alpha * my2F1(alpha, (i-2)/(j-2)) );
            covMat_BLP(j,i) = covMat_BLP(i,j);     % mirror
        end
    end
end

end 
