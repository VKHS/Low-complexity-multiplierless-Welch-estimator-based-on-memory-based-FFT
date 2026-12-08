function [bank, addr] = mbw_bank(i)
% MBW_BANK  Bank (n0 + n1 + n2 mod 4) and address (4 n2 + n1) of sample index i = 16 n2 + 4 n1 + n0.
n0 = mod(i, 4); n1 = mod(floor(i / 4), 4); n2 = floor(i / 16);
bank = mod(n0 + n1 + n2, 4);
addr = 4 * n2 + n1;
end
