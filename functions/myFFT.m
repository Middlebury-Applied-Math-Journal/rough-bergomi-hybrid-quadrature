function Y = myFFT(w, X)
% needs descirption
    m  = size(X,1);
    N2 = 2^nextpow2(2*m);
    Y  = real(ifft(fft(w(:), N2) .* fft(X, N2), [], 1));
    Y  = Y(1:m, :);
end