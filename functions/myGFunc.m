function G = myGFunc(x, H)

% gamma = -alpha
gamma = 0.5 - H;              
integrand = @(s) 1 ./ ((1 - s).^gamma .* (x - s).^gamma);
G = 2 * H * integral(integrand, 0, 1);

end