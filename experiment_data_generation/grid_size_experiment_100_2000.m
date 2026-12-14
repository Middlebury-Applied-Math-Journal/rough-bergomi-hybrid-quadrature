%% Paths
scriptDir  = fileparts(mfilename('fullpath'));   
rootDir    = fileparts(scriptDir);               
funcDir    = fullfile(rootDir, 'functions');
dataDir    = fullfile(rootDir, 'experiment_data');

addpath(funcDir);
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%% Grid size investigation data set creation 

alphaVal = [-0.45;-0.25;-0.05]; 
nSize = [100:100:2000]; 
T = 1; 
P = 5000;   % larger P for a good covariance estimate
seed = 22;
k=1;

s = length(alphaVal);
m=length(nSize);

%Initializing Error Vectors
error_Riemann = zeros(m,s);
error_BLP = zeros(m,s);

for j = 1:s
    for i=1:m
        alpha = alphaVal(j);
        n = nSize(i);
        %calculate the paths and the benchmark 
        [Zraw] = myBrownianNoise(k,n,P,seed);
        [covMat_BLP] = myCovBLP(n, T, alpha, k);
        [covMat_chol] = myCovChol(n, T, alpha);
        [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
        [Ypaths_riemann] = myRiemann(n, T, dW, alpha);

        % empirical covariance of each scheme
        cov_BLP = cov(Ypaths_BLP');
        cov_Riemann = cov(Ypaths_riemann');

        %get the error from the covariance
        error_BLP(i,j)= max(abs(cov_BLP(:)- covMat_chol(:)));
        error_Riemann(i,j) = max(abs(cov_Riemann(:)- covMat_chol(:)));
    end
end 

% Save outputs
save(fullfile(dataDir, 'grid_size_experiment_100_2000.mat'), ...
    'alphaVal', 'nSize', 'T', 'P', 'seed', ...
    'error_BLP', 'error_Riemann', '-v7.3');
