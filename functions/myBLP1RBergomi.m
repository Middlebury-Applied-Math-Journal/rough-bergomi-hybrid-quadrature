function [Ypaths_BLP,covMat_BLP,L_BLP, dW] = myBLP1RBergomi(alpha, n, T, P, seed)
% BLP algprothm to calculate thee rough Bergomi driver, for Kappa=1.
%   [Ypaths_BLP,covMat_BLP,L_BLP] = myBLP1RBergomi(alpha, n, T, P, seed)
%   alpha  : roughness index (H = alpha + 0.5)
%   n      : number of grid points
%   T      : time horizon
%   P      : number of paths
%   seed   : RNG seed (optional; omit or [] for no reseeding)

%this will later be changed to an input (this is the boundary between
%near and far
k = 1;

%setting the seed for rng
if nargin >= 5 && ~isempty(seed)
    rng(seed)
end

%building the required variables from inputs 
H= alpha + 0.5;
stepT = T/n;

% forward time grid buisling
t = stepT:stepT:T;
N = length(t);

%build a covariance matrix that we will use for the near field and the
%brownian increments 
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

%cholesky decomposition of the small covariance matrix 
[L_BLP,p]  = chol(covMat_BLP,"lower");


Ypaths_BLP = zeros(n,P);

% build the optimal b*k and wk
%initialize
bk_opt = zeros(n,1);
wk = zeros(n,1);

for i=1:length(bk_opt)
    bk_opt(i) = (((i^(alpha+1))-(i-1)^(alpha+1))/(alpha+1))^(1/alpha);
    wk(i) = (bk_opt(i)*T/n)^alpha;
end 

% Builid the increments and the power kernels for near field 

%the first row will be the dW the the rows will be the power kernels
Zraw = randn(k+1,n*P);

%make the draws Brownian 
Wall = L_BLP*Zraw;

%reshape
%get the brownians
dW = reshape(Wall(1,:), n,P);

%get the power kernels
powInt = reshape(Wall(2,:), n,P);

% split the grid into two parts
for j=1:P %calculate the near sum 
    Ypaths_BLP(1,j) = sqrt(2*alpha+1)*powInt(1,j);
    for i=2:n
        farSum = 0; %initialize the far sum
        for lag = (k+1):i
            farSum = farSum + wk(lag) * dW(i-lag+1, j);
        end
        nearSum = powInt(i,j);
        %generate the full path
        Ypaths_BLP(i,j) = sqrt(2*alpha+1)*(nearSum+farSum);
    end 
end 


end 