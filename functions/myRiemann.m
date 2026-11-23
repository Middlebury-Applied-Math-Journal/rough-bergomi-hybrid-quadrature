function [Ypaths_riemann] = myRiemann(n, T, dW, alpha)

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

Ypaths_riemann = myFFT(kernel_riemann, dW);

end 