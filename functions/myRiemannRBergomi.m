function [Ypaths_Riemann] = myRiemannRBergomi(alpha, n, T, P, dW)
% RiemannRBergomi rough Bergomi driver calculated via Riemann approximation.
%   [Ypaths_Riemann] = myRiemannRBergomi(alpha, n, T, P, seed)
%   alpha  : roughness index (H = alpha + 0.5)
%   n      : number of grid points
%   T      : time horizon
%   P      : number of paths
%   dW     : brownian increments generated within the BLP

H     = alpha + 0.5;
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

%Initialize the matrix
Ypaths_Riemann = zeros(n,P);

for j = 1:P
    for i = 1:n
        %kernel weights: how "old" the cell is 
        %dW: what is the cell's position
        Ypaths_Riemann(i,j) = sum(kernel_riemann(1:i) .* dW(i:-1:1, j));
    end
end


end 