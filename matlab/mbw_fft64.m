function [Xr, Xi] = mbw_fft64(xr, xi, cfg)
% MBW_FFT64  Memory-based radix-2^2 64-point FFT, bit-accurate (natural-order output = FFT/64).
%   Three radix-4 passes in place; operand m of butterfly t of pass p (1-based index +1):
%     pass 0: t + 16 m, twiddle W64^(t q);  pass 1: 16 u + v + 4 m, twiddle W64^(4 v q);
%     pass 2: 16 u + 4 v + m, no twiddle  (t = 4 u + v).
%   The four operands of a butterfly sit in four different banks (bank = digit sum mod 4,
%   see mbw_bank); the storage does not change the values, so a 64-word array stands in here.
w = cfg.w; c = cfg.c; E = c.E;
ar = xr(:).'; ai = xi(:).';
for p = 0:2
    for t = 0:15
        u = floor(t / 4); v = mod(t, 4);
        m = 0:3;
        switch p
            case 0, idx = t + 16 * m;
            case 1, idx = 16 * u + v + 4 * m;
            otherwise, idx = 16 * u + 4 * v + m;
        end
        a_r = ar(idx + 1); a_i = ai(idx + 1);
        b0r = mbw_vnh(a_r(1) + a_r(3)); b0i = mbw_vnh(a_i(1) + a_i(3));
        b2r = mbw_vnh(a_r(1) - a_r(3)); b2i = mbw_vnh(a_i(1) - a_i(3));
        b1r = mbw_vnh(a_r(2) + a_r(4)); b1i = mbw_vnh(a_i(2) + a_i(4));
        b3r = mbw_vnh(a_r(2) - a_r(4)); b3i = mbw_vnh(a_i(2) - a_i(4));
        yr = [mbw_vnh(b0r + b1r), mbw_vnh(b2r + b3i), mbw_vnh(b0r - b1r), mbw_vnh(b2r - b3i)];
        yi = [mbw_vnh(b0i + b1i), mbw_vnh(b2i - b3r), mbw_vnh(b0i - b1i), mbw_vnh(b2i + b3r)];
        if p < 2
            for q = 1:3
                if p == 0, e = t * q; else, e = 4 * v * q; end
                [tq, tr, ts] = mbw_twctl(e);
                [pr, pi_] = mbw_lane(yr(q + 1), yi(q + 1), tq, tr, ts, tr, c);
                yr(q + 1) = mbw_sat(mbw_rnd(pr, E), w);
                yi(q + 1) = mbw_sat(mbw_rnd(pi_, E), w);
            end
        end
        ar(idx + 1) = yr; ai(idx + 1) = yi;
    end
end
k = 0:63;
pos = 16 * mod(k, 4) + 4 * mod(floor(k / 4), 4) + floor(k / 16);   % digit reversal
Xr = ar(pos + 1); Xi = ai(pos + 1);
end
