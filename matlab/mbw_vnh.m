function y = mbw_vnh(v)
% MBW_VNH  Safe scaling of a butterfly output: v / 2 with von Neumann rounding,
%   floor(v / 2) with its least significant bit forced to 1 when v is odd.
h = floor(v / 2);
odd = mod(v, 2) ~= 0;
y = h + (odd & mod(h, 2) == 0);
end
