function [Zraw] = myBrownianNoise(k, n, P, seed)
% Row 1 -> Brownian increments, rows 2..k+1 -> power-kernel integrals.
% Row r always uses substream r, so it is identical for every k.
Zraw = zeros(k+1, n*P);
stream = RandStream('mrg32k3a', 'Seed', seed);
for r = 1:k+1
    stream.Substream = r;
    Zraw(r,:) = randn(stream, 1, n*P);
end
end