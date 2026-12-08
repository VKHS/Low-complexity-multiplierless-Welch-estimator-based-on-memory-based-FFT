function [pr, pi_] = mbw_lane(vr, vi, q, r, s, idx, c)
% MBW_LANE  One CCSSI lane, exact: ((-j)^q (a_r + j s b_r) (vr + j vi)) * N_idx.
%   q 0..3 trivial rotation, r 0..8 Gaussian integer (c.A, c.B), s = +1 / -1 direction,
%   idx 0..24 normaliser / FD tap / window tap (c.NV).  Vectorised over vr, vi.
switch mod(q, 4)
    case 0, ur = vr;  ui = vi;
    case 1, ur = vi;  ui = -vr;
    case 2, ur = -vr; ui = -vi;
    otherwise, ur = -vi; ui = vr;
end
a = c.A(r + 1);
b = c.B(r + 1) * s;
n = c.NV(idx + 1);
pr = (a * ur - b * ui) * n;
pi_ = (a * ui + b * ur) * n;
end
