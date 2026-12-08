function [pr, pi_] = mbw_lane(vr, vi, q, r, s, idx, c)
% MBW_LANE  One lane, exactly as the RTL, for the lane chosen by c.mode:
%   'paper', 'fine'  CCSSI: ((-j)^q (a_r + j s b_r) (vr + j vi)) * N_idx, exact
%   'mult'           ordinary multiplication: ((-j)^q (vr + j vi)) (CR_idx + j s CI_idx), exact
%   'cordic'         CORDIC: c.NI micro-rotations of ((-j)^q v) * 2^c.G towards s r pi/32
%                    (r = 0: bypass), then (x * NV_idx) >> c.G
%   q 0..3 trivial rotation, r 0..8 angle r pi/32, s = +1 / -1 direction, idx 0..24 constant
%   (twiddle r, FD tap 9..12, window taps 13..24).  Vectorised over vr, vi.
switch mod(q, 4)
    case 0, ur = vr;  ui = vi;
    case 1, ur = vi;  ui = -vr;
    case 2, ur = -vr; ui = -vi;
    otherwise, ur = -vi; ui = vr;
end
switch c.mode
    case 'mult'
        cr = c.CR(idx + 1);
        ci = c.CI(idx + 1) * s;
        pr = ur * cr - ci * ui;
        pi_ = ui * cr + ci * ur;
    case 'cordic'
        x = ur * 2^c.G;
        y = ui * 2^c.G;
        if r ~= 0
            z = s * c.THETA(r + 1) * ones(size(x));
            for i = 0:c.NI - 1
                d = 2 * (z >= 0) - 1;
                xs = floor(x / 2^i);
                ys = floor(y / 2^i);
                x = x - d .* ys;
                y = y + d .* xs;
                z = z - d * c.ATAN(i + 1);
            end
        end
        n = c.NV(idx + 1);
        pr = floor(x * n / 2^c.G);
        pi_ = floor(y * n / 2^c.G);
    otherwise
        a = c.A(r + 1);
        b = c.B(r + 1) * s;
        n = c.NV(idx + 1);
        pr = (a * ur - b * ui) * n;
        pi_ = (a * ui + b * ur) * n;
end
end
