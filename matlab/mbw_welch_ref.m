function P = mbw_welch_ref(x, window, K)
% MBW_WELCH_REF  Exact Welch estimate in double precision, on the scale of the hardware:
%   P(k) = (1/K) sum_s |DFT128(w x_s)(k)|^2 / 128^2, segments of 128 samples, hop 64,
%   periodic window, groups of K segments (rows).
x = x(:).';
n = numel(x);
nseg = floor(n / 64) - 1;
t = 0:127;
switch lower(window)
    case 'rect', wv = ones(1, 128);
    case 'hann', wv = 0.5 - 0.5 * cos(2 * pi * t / 128);
    case 'hamming', wv = 0.54 - 0.46 * cos(2 * pi * t / 128);
    case 'blackman', wv = 0.42 - 0.5 * cos(2 * pi * t / 128) + 0.08 * cos(4 * pi * t / 128);
end
g = floor(nseg / K);
P = zeros(g, 128);
for i = 1:g
    for s = (i - 1) * K + (1:K)
        seg = x((s - 1) * 64 + (1:128));
        P(i, :) = P(i, :) + abs(fft(seg .* wv)).^2 / 128^2;
    end
    P(i, :) = P(i, :) / K;
end
end
