function [Ypaths_chol] = myCholesky(n, T, dW, covMat_chol)

% Cholesky decomposition and path generation
[L, p] = chol(covMat_chol, "lower");
if p ~= 0
    error('choleskyRBergomi:notPD', ...
        'Covariance matrix not positive definite (chol failed at %d).', p);
end

%building the paths

%standardizing the Brownian increments  
Z = dW/sqrt(T/n);

%building the paths
Ypaths_chol = L*Z;

end 