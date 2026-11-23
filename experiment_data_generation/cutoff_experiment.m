%% Paths
scriptDir  = fileparts(mfilename('fullpath'));   
rootDir    = fileparts(scriptDir);               
funcDir    = fullfile(rootDir, 'functions');
dataDir    = fullfile(rootDir, 'experiment_data');

addpath(funcDir);
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%%Cut off point investigation data set creation 

alphaVal = [-0.45;-0.25;-0.05]; 
n = [1000]; 
T = 1; 
P = 5000;   % larger P for a good covariance estimate
seed = 22;
kVal=[0:1:3];

s = length(alphaVal);
m=length(kVal);

%Initializing Error Vectors
error_Riemann = NaN(m,s);
error_BLP = NaN(m,s);

for j = 1:s
    for i=1:m
        alpha = alphaVal(j);
        k = kVal(i);
        % skip k = 3 when alpha = -0.05
        if k == 3 && abs(alpha + 0.05) < 1e-12
            continue
        end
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
save(fullfile(dataDir, 'cutoff_experiment.mat'), ...
    'alphaVal', 'kVal', 'n' ,'T', 'P', 'seed', ...
    'error_BLP', 'error_Riemann', '-v7.3');
