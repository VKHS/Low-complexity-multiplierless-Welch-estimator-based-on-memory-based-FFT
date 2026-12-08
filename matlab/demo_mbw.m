% DEMO_MBW  PSD of a synthetic signal by the bit-accurate model and by the exact Welch estimate.
fs = 1000;                                    % Hz
n = 64 * 129;                                 % 129 chunks -> 128 segments -> 16 PSDs of K = 8
t = (0:n - 1) / fs;
rng(1);
x = sin(2 * pi * 10 * t) + 0.3 * sin(2 * pi * 50 * t) + 0.2 * randn(1, n);
w = 12;
xq = round(x / max(abs(x)) * 0.9 * (2^(w - 1) - 1));
cfg = mbw_cfg(w, 'paper', 'hann', 3);
P = mbw_welch_fixed(xq, zeros(size(xq)), cfg);
R = mbw_welch_ref(xq, 'hann', 8);
f = (0:64) * fs / 128;
plot(f, 10 * log10(mean(R(:, 1:65), 1) + eps), 'k', f, 10 * log10(mean(P(:, 1:65), 1) + eps), 'r--');
xlabel('frequency (Hz)'); ylabel('power (dB, input LSB^2 per bin)');
legend('exact Welch (double)', sprintf('hardware model, W = %d', w));
title('Low-complexity multiplierless Welch estimator');
sqnr = 10 * log10(sum(R(:).^2) / sum((P(:) - R(:)).^2));
fprintf('SQNR against the exact Welch estimate: %.2f dB\n', sqnr);
