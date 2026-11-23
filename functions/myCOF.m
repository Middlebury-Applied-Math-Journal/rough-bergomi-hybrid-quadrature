function a = myCOF(Y)
% Y: m x P, row k = Y(k/m). One estimate per path.
d1 = Y(3:end,:) - 2*Y(2:end-1,:) + Y(1:end-2,:);   % lag 1
d2 = Y(5:end,:) - 2*Y(3:end-2,:) + Y(1:end-4,:);   % lag 2
a  = log(sum(d2.^2,1) ./ sum(d1.^2,1)) / (2*log(2)) - 1/2;
end