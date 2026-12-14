%% Paths
scriptDir  = fileparts(mfilename('fullpath'));   
rootDir    = fileparts(scriptDir);               
funcDir    = fullfile(rootDir, 'functions');
dataDir    = fullfile(rootDir, 'experiment_data');

addpath(funcDir);
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%% Grid size investigation data set creation 

alphaVal = [-0.45;-0.25;-0.05]; 
nSize = [400:100:2000]; 
T = 1; 
P = 5000;   % larger P for a good covariance estimate
seed = 22;
k=1;

s = length(alphaVal);
m=length(nSize);

%Initializing Timing Arrays
time_Riemann = zeros(m,s);
time_BLP = zeros(m,s);
time_BLPSetup= zeros(m,s);
time_Chol = zeros(m,s);
time_CholSetup= zeros(m,s);

for j = 1:s
    for i=1:m
        alpha = alphaVal(j);
        n = nSize(i);
        %calculate the paths and the benchmark 
        [Zraw] = myBrownianNoise(k,n,P,seed);

        t0=tic;
        [covMat_BLP] = myCovBLP(n, T, alpha, k);
        time_BLPSetup(i,j) = toc(t0);

        t0=tic;
        [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
        time_BLP(i,j) = toc(t0);
       
        t0=tic;     
        [Ypaths_riemann] = myRiemann(n, T, dW, alpha);
        time_Riemann(i,j) = toc(t0);

        t0 = tic; 
        covMat_chol = myCovChol(n, T, alpha); 
        time_CholSetup(i,j) = toc(t0);
        t0 = tic; 
        Ypaths_chol = myCholesky(n, T, dW, covMat_chol); 
        time_Chol(i,j) = toc(t0);
    end
end 

save(fullfile(dataDir, 'timing_experiment_400_2000.mat'), ...
    'alphaVal', 'nSize', 'T', 'P', 'seed', ...
    'time_BLP', 'time_BLPSetup', 'time_Riemann', ...
    'time_Chol', 'time_CholSetup', '-v7.3');