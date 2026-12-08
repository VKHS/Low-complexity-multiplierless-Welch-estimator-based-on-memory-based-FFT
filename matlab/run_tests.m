function ok = run_tests(vecdir)
% RUN_TESTS  The MATLAB model against the golden vectors (vectors/manifest.json):
%   every lane output (lane_<mode>.txt: CCSSI paper / fine, multiplier, CORDIC) and every PSD
%   word of every set.
%   Works in MATLAB and in GNU Octave:  octave --no-gui --eval "addpath('matlab'); run_tests"
if nargin < 1
    here = fileparts(mfilename('fullpath'));
    vecdir = fullfile(here, '..', 'vectors');
end
man = jsondecode(fileread(fullfile(vecdir, 'manifest.json')));
ok = true;
modes = {'paper', 'fine', 'mult', 'cordic'};
for m = 1:numel(modes)
    c = mbw_consts(modes{m});
    L = load(fullfile(vecdir, ['lane_' modes{m} '.txt']));
    bad = 0;
    for i = 1:size(L, 1)
        s = 2 * L(i, 5) - 1;
        [pr, pi_] = mbw_lane(L(i, 1), L(i, 2), L(i, 3), L(i, 4), s, L(i, 6), c);
        bad = bad + (pr ~= L(i, 7)) + (pi_ ~= L(i, 8));
    end
    report(['lane_' modes{m}], bad == 0, sprintf('%d lane outputs exact', size(L, 1)), bad);
    ok = ok && bad == 0;
end
names = fieldnames(man.sets);
wnames = {'rect', 'hann', 'hamming', 'blackman'};
for i = 1:numel(names)
    e = man.sets.(names{i});
    cfg = mbw_cfg(e.w, e.mode, wnames{e.window_id + 1}, e.log2k);
    X = load(fullfile(vecdir, [names{i} '_in.txt']));
    Y = load(fullfile(vecdir, [names{i} '_out.txt']));
    starts = [find(X(:, 2) == 1); size(X, 1) + 1];
    psd = zeros(0, 128);
    for r = 1:numel(starts) - 1
        rec = starts(r):starts(r + 1) - 1;
        psd = [psd; mbw_welch_fixed(X(rec, 3), X(rec, 4), cfg)]; %#ok<AGROW>
    end
    got = reshape(psd.', [], 1);
    good = numel(got) == size(Y, 1) && all(got == Y(:, 2));
    report(names{i}, good, sprintf('%d samples, %d PSD words bit-exact', size(X, 1), size(Y, 1)), ...
           sum(got(1:min(end, size(Y, 1))) ~= Y(1:min(end, numel(got)), 2)));
    ok = ok && good;
end
if ok
    fprintf('ALL PASS\n');
else
    fprintf('SOME FAIL\n');
    if exist('OCTAVE_VERSION', 'builtin') == 0, error('run_tests failed'); else, exit(1); end
end
end

function report(name, good, what, nbad)
if good
    fprintf('PASS %-28s %s\n', name, what);
else
    fprintf('FAIL %-28s %d mismatches\n', name, nbad);
end
end
