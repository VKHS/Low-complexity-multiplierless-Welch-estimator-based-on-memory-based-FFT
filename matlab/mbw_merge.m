function [yr, yi] = mbw_merge(x1r, x1i, x2r, x2i, cfg)
% MBW_MERGE  Segment spectrum Y(0..127) from two chunk spectra (bit-accurate, Eqs. 7, 8).
%   Y(2n)   = E(n) = (X1(n) + X2(n)) / 2                       (von Neumann rounding)
%   Y(2n+1) = O(n) = -j sum_p c_p [D(n-p) - D(n+1+p)],  D = (X1 - X2) / 2   (8-tap FD filter)
w = cfg.w; c = cfg.c; E = c.E;
er = mbw_vnh(x1r + x2r); ei = mbw_vnh(x1i + x2i);
dr = mbw_vnh(x1r - x2r); di = mbw_vnh(x1i - x2i);
orr = zeros(1, 64); oi = zeros(1, 64);
for n = 0:63
    sr = 0; si = 0;
    for p = 0:3
        a = mod(n - p, 64) + 1; b = mod(n + 1 + p, 64) + 1;
        [pr, pi_] = mbw_lane(dr(a) - dr(b), di(a) - di(b), 0, 0, 1, 9 + p, c);
        sr = sr + pr; si = si + pi_;
    end
    ur = mbw_rnd(sr, E); ui = mbw_rnd(si, E);
    orr(n + 1) = mbw_sat(ui, w);                 % -j u = (u.im, -u.re)
    oi(n + 1) = mbw_sat(-ur, w);
end
yr = zeros(1, 128); yi = zeros(1, 128);
yr(1:2:end) = er; yi(1:2:end) = ei;
yr(2:2:end) = orr; yi(2:2:end) = oi;
end
