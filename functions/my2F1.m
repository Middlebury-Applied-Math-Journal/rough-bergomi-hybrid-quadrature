function F = my2F1(alpha, x)
% Evaluates 2F1(-alpha, 1, alpha+2, x) via Euler's integral representation.
% Valid for alpha > -1 (so that c - b = alpha + 1 > 0) and x < 1.
integrand = @(t) (1 - t).^alpha .* (1 - x.*t).^alpha;
F = (alpha + 1) * integral(integrand, 0, 1);
end