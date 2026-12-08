function [q, r, s] = mbw_twctl(e)
% MBW_TWCTL  W64^e = (-j)^q * (rotation r*pi/32 in direction s).
e = mod(e, 64);
Q = floor(e / 16);
r16 = mod(e, 16);
if r16 > 8
    q = mod(Q + 1, 4); r = 16 - r16; s = 1;
else
    q = Q; r = r16; s = -1;
end
end
