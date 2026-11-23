function [covMat_BLP] = myCovBLP(n, T, alpha, k)

%building the required variables from inputs 
H= alpha + 0.5;
stepT = T/n;

% forward time grid building
t = stepT:stepT:T;
N = length(t);

%build a covariance matrix that we will use for the near field and the
%brownian increments 
covMat_BLP = zeros(k+1,k+1);

covMat_BLP(1,1) = T/n;

%first row and column building
for i=2:k+1
    covMat_BLP(1,i) = ((((i-1)^(alpha+1))-((i-2)^(alpha+1)))/(alpha+1))*((T/n)^(alpha+1));
    covMat_BLP(i,1) = ((((i-1)^(alpha+1))-((i-2)^(alpha+1)))/(alpha+1))*((T/n)^(alpha+1));
end 

%other inputs
for i = 2:k+1
    for j = i:k+1                
        if i == j %diagonal entries
            covMat_BLP(i,j) = (((i-1)^(2*alpha+1) - (i-2)^(2*alpha+1))/(2*alpha+1)) * (T/n)^(2*alpha+1);
        else %off diagonal entries
            covMat_BLP(i,j) = (1/((alpha+1)*(n/T)^(2*alpha+1))) * ...
                ( (i-1)^(alpha+1) * (j-1)^alpha * my2F1(alpha, (i-1)/(j-1)) ...
                - (i-2)^(alpha+1) * (j-2)^alpha * my2F1(alpha, (i-2)/(j-2)) );
            covMat_BLP(j,i) = covMat_BLP(i,j);     % mirror
        end
    end
end

end 
