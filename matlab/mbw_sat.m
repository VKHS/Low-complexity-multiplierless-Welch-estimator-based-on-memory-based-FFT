function y = mbw_sat(v, w)
% MBW_SAT  Clamp to the w-bit two's complement range.
y = min(max(v, -2^(w - 1)), 2^(w - 1) - 1);
end
