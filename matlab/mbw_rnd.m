function y = mbw_rnd(p, e)
% MBW_RND  p / 2^e rounded half up: floor((p + 2^(e-1)) / 2^e); e = 0 returns p.
if e == 0
    y = p;
else
    y = floor((p + 2^(e - 1)) / 2^e);
end
end
