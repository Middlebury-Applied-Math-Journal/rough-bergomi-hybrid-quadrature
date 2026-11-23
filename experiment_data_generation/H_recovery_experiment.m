%% Paths

scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
addpath(fullfile(rootDir, 'functions'));
dataDir   = fullfile(rootDir, 'experiment_data');
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%startat and end at +-0.49 because alpha 
alphaVal = [-0.49:0.1:0.49]; 
m=500;
s=[1,2,5];
nVal = m*s; 
T = 1; 
P = 10000;   % larger P for a good covariance estimate
k=1;
seed=22;

l=length(alphaVal);

%initializing the vectors 
d1_Chol = NaN(l,1);
d2_Chol = NaN(l,1);

d1_1_BLP = NaN(l,1);
d1_1_Riemann = NaN(l,1);

d1_2_BLP = NaN(l,1);
d1_2_Riemann = NaN(l,1);

d1_5_BLP = NaN(l,1);
d1_5_Riemann = NaN(l,1);

aHat_Chol=NaN(l,P);
aHat_1_BLP=NaN(l,P);
aHat_1_Riemann=NaN(l,P);

aHat_2_BLP=NaN(l,P);
aHat_2_Riemann=NaN(l,P);

aHat_5_BLP=NaN(l,P);
aHat_5_Riemann=NaN(l,P);

%%

for j=1:l
        %calculate the paths and the benchmark 
        alpha = alphaVal(j);
        n = nVal(1);
        %calculate the paths and the benchmark 
        [Zraw] = myBrownianNoise(k,n,P,seed);
        [covMat_BLP] = myCovBLP(n, T, alpha, k);
        [covMat_chol] = myCovChol(n, T, alpha);
        [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
        [Ypaths_Riemann] = myRiemann(n, T, dW, alpha);
        [Ypaths_chol] = myCholesky(n, T, dW, covMat_chol);

        d2_Chol = Ypaths_chol(5:m,:) - 2*Ypaths_chol(3:m-2,:) + Ypaths_chol(1:m-4,:);    % lag 2
        d1_Chol = Ypaths_chol(3:m,:) - 2*Ypaths_chol(2:m-1,:) + Ypaths_chol(1:m-2,:);    % lag 1
        aHat_Chol(j,:) = log(sum(d2_Chol.^2,1)./sum(d1_Chol.^2,1))/(2*log(2)) - 1/2;
        
        d2_1_BLP = Ypaths_BLP(5:m,:) - 2*Ypaths_BLP(3:m-2,:) + Ypaths_BLP(1:m-4,:);    % lag 2
        d1_1_BLP= Ypaths_BLP(3:m,:) - 2*Ypaths_BLP(2:m-1,:) + Ypaths_BLP(1:m-2,:);    % lag 1
        aHat_1_BLP(j,:) = log(sum(d2_1_BLP.^2,1)./sum(d1_1_BLP.^2,1))/(2*log(2)) - 1/2;
        
        d2_1_Riemann = Ypaths_Riemann(5:m,:) - 2*Ypaths_Riemann(3:m-2,:) + Ypaths_Riemann(1:m-4,:);    % lag 2
        d1_1_Riemann= Ypaths_Riemann(3:m,:) - 2*Ypaths_Riemann(2:m-1,:) + Ypaths_Riemann(1:m-2,:);    % lag 1
        aHat_1_Riemann(j,:) = log(sum(d2_1_Riemann.^2,1)./sum(d1_1_Riemann.^2,1))/(2*log(2)) - 1/2;
end 

bias_Chol = mean(aHat_Chol,2) - alphaVal(:);
sd_Chol = std(aHat_Chol,0,2);

bias_1_BLP = mean(aHat_1_BLP,2) - alphaVal(:);
sd_1_BLP = std(aHat_1_BLP,0,2);

bias_1_Riemann = mean(aHat_1_Riemann,2) - alphaVal(:);
sd_1_Riemann = std(aHat_1_Riemann,0,2);

%% for s = 2
for j=1:l
    %calculate the paths and the benchmark 
    alpha = alphaVal(j);
    n = nVal(2);
    %calculate the paths and the benchmark 
    [Zraw] = myBrownianNoise(k,n,P,seed);
    [covMat_BLP] = myCovBLP(n, T, alpha, k);
    [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
    [Ypaths_Riemann] = myRiemann(n, T, dW, alpha);

    idx = s(2):s(2):n;
    Ypaths_BLP = Ypaths_BLP(idx,:);
    Ypaths_Riemann = Ypaths_Riemann(idx,:);

    d2_2_BLP = Ypaths_BLP(5:m,:) - 2*Ypaths_BLP(3:m-2,:) + Ypaths_BLP(1:m-4,:);    % lag 2
    d1_2_BLP= Ypaths_BLP(3:m,:) - 2*Ypaths_BLP(2:m-1,:) + Ypaths_BLP(1:m-2,:);    % lag 1
    aHat_2_BLP(j,:) = log(sum(d2_2_BLP.^2,1)./sum(d1_2_BLP.^2,1))/(2*log(2)) - 1/2;

    d2_2_Riemann = Ypaths_Riemann(5:m,:) - 2*Ypaths_Riemann(3:m-2,:) + Ypaths_Riemann(1:m-4,:);    % lag 2
    d1_2_Riemann= Ypaths_Riemann(3:m,:) - 2*Ypaths_Riemann(2:m-1,:) + Ypaths_Riemann(1:m-2,:);    % lag 1
    aHat_2_Riemann(j,:) = log(sum(d2_2_Riemann.^2,1)./sum(d1_2_Riemann.^2,1))/(2*log(2)) - 1/2;
end 

bias_2_BLP = mean(aHat_2_BLP,2) - alphaVal(:);
sd_2_BLP = std(aHat_2_BLP,0,2);

bias_2_Riemann = mean(aHat_2_Riemann,2) - alphaVal(:);
sd_2_Riemann = std(aHat_2_Riemann,0,2);

%% for s = 5
for j=1:l
    %calculate the paths and the benchmark 
    alpha = alphaVal(j);
    n = nVal(3);
    %calculate the paths and the benchmark 
    [Zraw] = myBrownianNoise(k,n,P,seed);
    [covMat_BLP] = myCovBLP(n, T, alpha, k);
    [Ypaths_BLP, dW] = myBLP(n, T, alpha, k, P, covMat_BLP, Zraw);
    [Ypaths_Riemann] = myRiemann(n, T, dW, alpha);

    idx = s(3):s(3):n;
    Ypaths_BLP = Ypaths_BLP(idx,:);
    Ypaths_Riemann = Ypaths_Riemann(idx,:);

    d2_5_BLP = Ypaths_BLP(5:m,:) - 2*Ypaths_BLP(3:m-2,:) + Ypaths_BLP(1:m-4,:);    % lag 2
    d1_5_BLP= Ypaths_BLP(3:m,:) - 2*Ypaths_BLP(2:m-1,:) + Ypaths_BLP(1:m-2,:);    % lag 1
    aHat_5_BLP(j,:) = log(sum(d2_5_BLP.^2,1)./sum(d1_5_BLP.^2,1))/(2*log(2)) - 1/2;

    d2_5_Riemann = Ypaths_Riemann(5:m,:) - 2*Ypaths_Riemann(3:m-2,:) + Ypaths_Riemann(1:m-4,:);    % lag 2
    d1_5_Riemann= Ypaths_Riemann(3:m,:) - 2*Ypaths_Riemann(2:m-1,:) + Ypaths_Riemann(1:m-2,:);    % lag 1
    aHat_5_Riemann(j,:) = log(sum(d2_5_Riemann.^2,1)./sum(d1_5_Riemann.^2,1))/(2*log(2)) - 1/2;
end 

bias_5_BLP = mean(aHat_5_BLP,2) - alphaVal(:);
sd_5_BLP = std(aHat_5_BLP,0,2);

bias_5_Riemann = mean(aHat_5_Riemann,2) - alphaVal(:);
sd_5_Riemann = std(aHat_5_Riemann,0,2);

%%

save(fullfile(dataDir, 'COFexperiment.mat'), 'alphaVal', 'm','nVal', 's', 'P', 'seed', ...
    'bias_Chol', 'sd_Chol', 'bias_1_BLP', 'bias_2_BLP', 'bias_5_BLP','sd_1_BLP', 'sd_2_BLP','sd_5_BLP', ...
    'bias_1_Riemann', 'bias_2_Riemann','bias_5_Riemann','sd_1_Riemann','sd_2_Riemann','sd_5_Riemann');