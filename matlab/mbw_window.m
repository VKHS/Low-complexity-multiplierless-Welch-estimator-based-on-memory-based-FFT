function [zr, zi] = mbw_window(yr, yi, cfg)
% MBW_WINDOW  Frequency-domain window (Table 3, Eq. 10), bit-accurate:
%   Yw(k) = h0 Y(k) + h1 [Y(k-1) + Y(k+1)] + h2 [Y(k-2) + Y(k+2)]  (k mod 128),
%   three lane products, one rounding, saturation.
w = cfg.w; c = cfg.c; E = c.E;
base = 13 + 3 * cfg.window_id;
t0r = yr; t0i = yi;
t1r = circshift(yr, [0 1]) + circshift(yr, [0 -1]); t1i = circshift(yi, [0 1]) + circshift(yi, [0 -1]);
t2r = circshift(yr, [0 2]) + circshift(yr, [0 -2]); t2i = circshift(yi, [0 2]) + circshift(yi, [0 -2]);
[p0r, p0i] = mbw_lane(t0r, t0i, 0, 0, 1, base, c);
[p1r, p1i] = mbw_lane(t1r, t1i, 0, 0, 1, base + 1, c);
[p2r, p2i] = mbw_lane(t2r, t2i, 0, 0, 1, base + 2, c);
zr = mbw_sat(mbw_rnd(p0r + p1r + p2r, E), w);
zi = mbw_sat(mbw_rnd(p0i + p1i + p2i, E), w);
end
