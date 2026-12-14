%% Empirical Covariance and Sample Path Graphing 

% Paths
scriptDir  = fileparts(mfilename('fullpath'));   
rootDir    = fileparts(scriptDir);               
funcDir    = fullfile(rootDir, 'functions');
dataDir    = fullfile(rootDir, 'experiment_data');

addpath(funcDir);
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%% Inputs
%startat and end at +-0.49 because alpha 
alphaVal = [-0.45;-0.25;-0.05]; 
n = 1000; 
T = 1; 
P = 5000;   % larger P for a good covariance estimate
seed = 22;
k=1;

m=length(alphaVal);

%Initialize matrices to store the samples paths 
Y_graph_chol = zeros(n,m);
Y_graph_Riemann = zeros(n,m);
Y_graph_BLP = zeros(n,m);

%%
for i=1:m
    %calculate the paths and the benchmark 
    alpha = alphaVal(i);
    %calculate the paths and the benchmark 
    [Zraw] = myBrownianNoise(k,n,P,seed);
    [covMat_BLP] = myCovBLP(n, T, alpha, k);
    [covMat_chol] = myCovChol(n, T, alpha);
    [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
    [Ypaths_Riemann] = myRiemann(n, T, dW, alpha);
    [Ypaths_chol] = myCholesky(n, T, dW, covMat_chol);

    %store paths for graphing
    Y_graph_BLP(:,i) = Ypaths_BLP(:,1);
    Y_graph_Riemann(:,i) = Ypaths_Riemann(:,1); 
    Y_graph_chol(:,i) = Ypaths_chol(:,1);

end 

% Save outputs
%% Save outputs
save(fullfile(dataDir, 'vol_path_generation.mat'), ...
    'alphaVal', 'k', 'n' ,'T', 'P', 'seed', 'Y_graph_BLP', 'Y_graph_Riemann', 'Y_graph_chol', ...
'-v7.3');
