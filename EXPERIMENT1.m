%% Empirical Covariance and Sample Path Graphing 

%Inputs
%startat and end at +-0.49 because alpha 
alpha = [-0.49:0.1:0.49]; 
n = 1000; 
T = 1; 
P = 5000;   % larger P for a good covariance estimate
seed = 22;

m=length(alpha);

%Initialize matrices to store the samples paths 
Y_graph_chol = zeros(n,m);
Y_graph_Riemann = zeros(n,m);
Y_graph_BLP = zeros(n,m);

%Initializing Error Vectors
error_Riemann = zeros(m,1);
error_BLP = zeros(m,1);
            
for i=1:m
    %calculate the paths and the benchmark 
    [Ypaths_BLP, ~, ~, dW] = myBLP1RBergomi(alpha(i), n, T, P, seed);
    Ypaths_Riemann = myRiemannRBergomi(alpha(i), n, T, P, dW);
    [Ypaths, covMat_true] = mycholeskyRBergomi(alpha(i), n, T, P, dW);
    
    % empirical covariance of each scheme
    cov_BLP = cov(Ypaths_BLP');
    cov_Riemann = cov(Ypaths_Riemann');

    %get the error from the covariance
    error_BLP(i)= norm(cov_BLP- covMat_true, 'fro');
    error_Riemann(i) = norm(cov_Riemann - covMat_true, 'fro');
    
    %store paths for graphing
    Y_graph_BLP(:,i) = Ypaths_BLP(:,1);
    Y_graph_Riemann(:,i) = Ypaths_Riemann(:,1); 
    Y_graph_chol(:,i) = Ypaths(:,1);

end 

% Save outputs
save('covError_experiment2.mat', ...
    'alpha', 'n', 'T', 'P', 'seed', ...
    'error_BLP', 'error_Riemann', ...
    'Y_graph_BLP', 'Y_graph_Riemann', 'Y_graph_chol', '-v7.3');

%% Plotting 

figure
hold on
plot(Y_graph_chol(:,1))
plot(Y_graph_BLP(:,1))
plot(Y_graph_Riemann(:,1))

hold off 

figure 
hold on 
plot(alpha,error_Riemann)
plot(alpha, error_BLP)

%% Plotting

%Sample paths (first alpha value)
figure
hold on
t = (1:n)' * (T/n);                       % time axis
plot(t, Y_graph_chol(:,1),    'g-',  'LineWidth', 1.5)
plot(t, Y_graph_BLP(:,1),     'b-',  'LineWidth', 1.0)
plot(t, Y_graph_Riemann(:,1), 'r-', 'LineWidth', 1.0)
hold off
grid on
box on
xlabel('$t$', 'Interpreter', 'latex')
ylabel('$Y(t)$', 'Interpreter', 'latex')
title(sprintf('Sample path of the driver ($\\alpha = %.2f$)', alpha(1)), ...
    'Interpreter', 'latex')
legend({'Cholesky (exact)', 'BLP hybrid', 'Riemann'}, ...
    'Location', 'best', 'Interpreter', 'latex')
set(gca, 'FontSize', 12)

%% Plotting

%Sample paths (first alpha value)
figure
hold on
t = (1:n)' * (T/n);                       % time axis
plot(t, Y_graph_chol(:,3),    'g-',  'LineWidth', 1.5)
plot(t, Y_graph_BLP(:,3),     'b-',  'LineWidth', 1.0)
plot(t, Y_graph_Riemann(:,3), 'r-', 'LineWidth', 1.0)
hold off
grid on
box on
xlabel('$t$', 'Interpreter', 'latex')
ylabel('$Y(t)$', 'Interpreter', 'latex')
title(sprintf('Sample path of the driver ($\\alpha = %.2f$)', alpha(3)), ...
    'Interpreter', 'latex')
legend({'Cholesky (exact)', 'BLP hybrid', 'Riemann'}, ...
    'Location', 'best', 'Interpreter', 'latex')
set(gca, 'FontSize', 12)

%% Plotting

%Sample paths (first alpha value)
figure
hold on
t = (1:n)' * (T/n);                       % time axis
plot(t, Y_graph_chol(:,5),    'g-',  'LineWidth', 1.5)
plot(t, Y_graph_BLP(:,5),     'b-',  'LineWidth', 1.0)
plot(t, Y_graph_Riemann(:,5), 'r-', 'LineWidth', 1.0)
hold off
grid on
box on
xlabel('$t$', 'Interpreter', 'latex')
ylabel('$Y(t)$', 'Interpreter', 'latex')
title(sprintf('Sample path of the driver ($\\alpha = %.2f$)', alpha(5)), ...
    'Interpreter', 'latex')
legend({'Cholesky (exact)', 'BLP hybrid', 'Riemann'}, ...
    'Location', 'best', 'Interpreter', 'latex')
set(gca, 'FontSize', 12)


%% Covariance error vs alpha 
figure
hold on
plot(alpha, error_Riemann, 'r--o', 'LineWidth', 1.5, 'MarkerFaceColor', 'r')
plot(alpha, error_BLP,     'b-s',  'LineWidth', 1.5, 'MarkerFaceColor', 'b')
hold off
grid on
box on
xlabel('$\alpha$', 'Interpreter', 'latex')
ylabel('Covariance error (Frobenius norm)', 'Interpreter', 'latex')
title('Covariance error vs.\ roughness', 'Interpreter', 'latex')
legend({'Riemann', 'BLP hybrid'}, 'Location', 'best', 'Interpreter', 'latex')
set(gca, 'FontSize', 12)




            
     
