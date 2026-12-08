function [psd, nseg] = mbw_welch_fixed(xr, xi, cfg)
% MBW_WELCH_FIXED  Bit-accurate Welch PSD of one record (rows: groups of K segments, 128 bins).
%   x is cut into 64-sample chunks; chunk c >= 2 forms a segment with chunk c-1 (50 % overlap);
%   each segment: FFT64 of the new chunk, merge, window, |.|^2; the Save/Add unit adds
%   round(|Yw|^2 / K) over K = 2^log2k segments.  An incomplete last group gives no row.
if nargin < 3, cfg = xi; xi = zeros(size(xr)); end
xr = xr(:).'; xi = xi(:).';
nch = floor(numel(xr) / 64);
K = cfg.k;
psd = zeros(0, 128);
acc = zeros(1, 128);
nseg = 0;
prev_r = []; prev_i = [];
for ch = 1:nch
    seg = (ch - 1) * 64 + (1:64);
    [Xr, Xi] = mbw_fft64(xr(seg), xi(seg), cfg);
    if ~isempty(prev_r)
        [yr, yi] = mbw_merge(prev_r, prev_i, Xr, Xi, cfg);
        [zr, zi] = mbw_window(yr, yi, cfg);
        p = zr.^2 + zi.^2;
        q = mbw_rnd(p, cfg.log2k);
        j = mod(nseg, K);
        if j == 0, acc = q; else, acc = acc + q; end
        if j == K - 1, psd(end + 1, :) = acc; end %#ok<AGROW>
        nseg = nseg + 1;
    end
    prev_r = Xr; prev_i = Xi;
end
end
