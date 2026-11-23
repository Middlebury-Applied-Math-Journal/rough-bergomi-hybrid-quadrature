function [covMat_chol] = myCovChol(n, T, alpha)

H     = alpha + 0.5;
stepT = T/n;

% forward time grid
t = stepT:stepT:T;
N = length(t);

% build the covariance matrix
covMat_chol = zeros(N,N);
for i = 1:N
    for j = 1:N
        u = min(t(i), t(j));
        v = max(t(i), t(j));
        if u == v
            covMat_chol(i,j) = t(i)^(2*H);
        else
            x = v/u;
            G = myGFunc(x, H);
            covMat_chol(i,j) = (u^(2*H))*G;
        end
    end
end