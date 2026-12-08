function cfg = mbw_cfg(w, mode, window, log2k)
% MBW_CFG  Configuration of the estimator.
%   cfg = mbw_cfg(w, mode, window, log2k)
%   w      word length of the data path, 8..24 (inputs, banks, butterfly, filters)
%   mode   the lane: 'paper' (CCSSI, Gaussian integers of Table 1 / Fig. 4), 'fine' (CCSSI,
%          repository set), 'mult' (ordinary multiplication) or 'cordic' (CORDIC)
%   window 'rect' | 'hann' | 'hamming' | 'blackman' (applied in the frequency domain)
%   log2k  the PSD averages K = 2^log2k segments (Save/Add unit)
if nargin < 1, w = 16; end
if nargin < 2, mode = 'paper'; end
if nargin < 3, window = 'hann'; end
if nargin < 4, log2k = 3; end
assert(w >= 8 && w <= 24, 'mbw_cfg: w must be 8..24');
names = {'rect', 'hann', 'hamming', 'blackman'};
wid = find(strcmpi(window, names), 1) - 1;
assert(~isempty(wid), 'mbw_cfg: unknown window');
cfg = struct('w', w, 'mode', lower(mode), 'window', lower(window), 'window_id', wid, ...
             'log2k', log2k, 'k', 2^log2k, 'c', mbw_consts(mode));
end
