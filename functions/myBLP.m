function [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw)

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