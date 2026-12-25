function nfail = run_tests()
%RUN_TESTS  Self-test of the msentropy toolbox (MATLAB).
%
%   RUN_TESTS runs every check, prints one line per group and raises an
%   error if any check fails.  NFAIL = RUN_TESTS returns the number of
%   failed checks instead of raising an error.
%
%   The reference values in testdata/reference.json were computed with the
%   earlier, unversioned release of the toolbox, so passing these tests
%   means this release reproduces its numbers.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
td = fullfile(fileparts(fileparts(here)), 'testdata');

nfail = 0;
ntotal = 0;

% ---- 1. Reference values from the earlier release ----------------------
ref = jsondecode(fileread(fullfile(td, 'reference.json')));
bad = 0;
worst = 0;
for c = 1:numel(ref.cases)
    k = ref.cases(c);
    x = load_signal(td, k.signal);
    want = str2double(k.expected(:));
    got = msentropy(x, k.m, k.r, k.scales);
    fin = isfinite(want);
    same_kind = isequal(isnan(want), isnan(got)) && isequal(isinf(want), isinf(got));
    d = max([0; abs(got(fin) - want(fin))]);
    worst = max(worst, d);
    if ~same_kind || d > 1e-12 || ~isequal(size(got), [k.scales 1])
        bad = bad + 1;
        fprintf('   reference case %s differs (max difference %g)\n', k.id, d);
    end
end
[nfail, ntotal] = report(nfail, ntotal, bad == 0, ...
    sprintf('reference values, %d cases (largest difference %.1e)', numel(ref.cases), worst));

% ---- 2. Counts agree with the definition (brute force) -----------------
white = load_signal(td, 'white_2000.txt');
rr    = load_signal(td, 'rrlike_3000.txt');
bad = 0;
ncase = 0;
segs = {white(1:60), white(101:230), rr(1:90), rr(500:560), white(1:7)};
for s = 1:numel(segs)
    y = segs{s};
    for m = 0:3
        for inclusive = [false true]
            % raw units: integer data give many exact ties with r = 20
            for r = [0.2 0.5 20]
                [~, A, B] = spen(y, m, r, 'Normalize', false, 'Inclusive', inclusive);
                [A0, B0] = brute_count(y, m, r, inclusive);
                ncase = ncase + 1;
                if A ~= A0 || B ~= B0
                    bad = bad + 1;
                end
            end
        end
    end
end
[nfail, ntotal] = report(nfail, ntotal, bad == 0, ...
    sprintf('match counts equal the definition, %d cases', ncase));

% Longer series use a sorted, banded comparison.  It must give the same
% counts: continuous data, integer data with many exact ties, both
% tolerance rules, and M from 0 to 3.
long = repmat(white, 2, 1) + 0.01 * (1:4000)' / 4000;
[~, A, B] = spen(long, 2, 0.15);
[A0, B0] = brute_count((long - mean(long)) / std(long - mean(long)), 2, 0.15, false);
ok = A == A0 && B == B0;
for m = 0:3
    for inclusive = [false true]
        for r = [3 20 400]
            [~, A, B] = spen(rr(1:1500), m, r, 'Normalize', false, 'Inclusive', inclusive);
            [A0, B0] = brute_count(rr(1:1500), m, r, inclusive);
            ok = ok && A == A0 && B == B0;
        end
    end
end
[nfail, ntotal] = report(nfail, ntotal, ok, 'long series (banded method) equal the definition, 25 cases');

% ---- 3. Coarse-graining -------------------------------------------------
ok = isequal(coarsegraining((1:10)', 3), [2; 5; 8]) && ...
     isequal(coarsegraining(1:10, 3), [2; 5; 8]) && ...
     isequal(coarsegraining(white, 1), white) && ...
     isequal(size(coarsegraining(white, 7)), [285 1]);
c7 = coarsegraining(white, 7);
blockmean = mean(reshape(white(1:285 * 7), 7, 285), 1)';
ok = ok && max(abs(c7 - blockmean)) < 1e-14;
cm = coarsegraining([white rr(1:2000)], 4);
ok = ok && isequal(cm(:, 1), coarsegraining(white, 4)) && isequal(cm(:, 2), coarsegraining(rr(1:2000), 4));
ok = ok && isempty(coarsegraining(white(1:5), 9));
[nfail, ntotal] = report(nfail, ntotal, ok, 'coarsegraining');

% ---- 4. Consistency between the functions -------------------------------
[e, info] = msentropy(white, 2, 0.15, 20);
[e1, A1, B1] = spen(white, 2, 0.15);
ok = isequal(e1, e(1)) && A1 == info.A(1) && B1 == info.B(1);
ok = ok && isequal(msentropy(white', 2, 0.15, 20), e);                 % row input
ok = ok && isequal(msentropy(white, 2, 0.15, [1 5 20]), e([1 5 20]));  % listed scales
ok = ok && isequal(msentropy(white), e);                                % defaults
ok = ok && isequal(msentropy(single(rr), 2, 0.15, 5), msentropy(rr, 2, 0.15, 5));
X = [white, rr(1:2000), white(end:-1:1)];
[E, infoX] = msentropy(X, 1, 0.35, 5);
ok = ok && isequal(size(E), [5 3]);
for k = 1:3
    ok = ok && isequal(E(:, k), msentropy(X(:, k), 1, 0.35, 5));
end
ok = ok && isequal(size(infoX.A), [5 3]) && isequal(infoX.npoints, floor(2000 ./ (1:5)'));
ok = ok && isequal(info.scales, (1:20)') && info.m == 2 && info.r == 0.15 && ischar(info.version);
ok = ok && all(-log(info.A ./ info.B) == e);
ok = ok && isequal(spen(X, 1, 0.35), E(1, :));
% Normalising by hand gives the same entropy as the default.
z = (white - mean(white)) / std(white - mean(white));
ok = ok && isequal(msentropy(z, 2, 0.15, 10, 'Normalize', false), e(1:10));
% A tolerance in raw units equals the same tolerance in SD units.
eraw = msentropy(white, 2, 0.15 * std(white), 10, 'Normalize', false);
ok = ok && max(abs(eraw - e(1:10))) < 1e-9;
[nfail, ntotal] = report(nfail, ntotal, ok, 'consistency between functions, shapes and options');

% ---- 5. Strict and inclusive tolerance ----------------------------------
[~, As, Bs] = spen(rr, 2, 20, 'Normalize', false);
[~, Ai, Bi] = spen(rr, 2, 20, 'Normalize', false, 'Inclusive', true);
ok = Bi > Bs && Ai > As;
ok = ok && isequal(spen(white, 2, 0.15, 'Inclusive', true), spen(white, 2, 0.15));  % no ties in continuous data
[nfail, ntotal] = report(nfail, ntotal, ok, 'strict and inclusive tolerance');

% ---- 6. Values that cannot be estimated ---------------------------------
ok = all(isnan(msentropy(ones(50, 1), 2, 0.15, 3)));                  % constant
xn = white(1:100); xn(40) = NaN;
ok = ok && all(isnan(msentropy(xn, 2, 0.15, 3)));                      % missing value
xi = white(1:100); xi(7) = Inf;
ok = ok && all(isnan(msentropy(xi, 2, 0.15, 3)));
ok = ok && all(isnan(msentropy(white(1:3), 2, 0.15, 2)));              % too short
es = msentropy(white(1:30), 2, 0.15, [1 40]);
ok = ok && isnan(es(2));                                               % scale longer than the series
[ea, Aa, Ba] = spen([1 1.01 3 5 7 9 11]', 1, 0.1, 'Normalize', false);
ok = ok && Ba == 1 && Aa == 0 && isinf(ea) && ea > 0;                  % A = 0 gives +Inf
[eb, Ab, Bb] = spen([1 3 5 7 9 11]', 1, 0.1, 'Normalize', false);
ok = ok && Bb == 0 && Ab == 0 && isnan(eb);                            % B = 0 gives NaN
ok = ok && spen(5 * ones(40, 1), 2, 0.5, 'Normalize', false) == 0;     % constant, raw units
[nfail, ntotal] = report(nfail, ntotal, ok, 'Inf and NaN for values that cannot be estimated');

% ---- 7. Complexity index ------------------------------------------------
v = [1; 2; Inf; 4; NaN];
ok = complexity_index(v) == 7 / 3 && complexity_index(v, 1:2) == 1.5 && ...
     isnan(complexity_index(v, [], 'sum')) && complexity_index(v, [1 2 4], 'sum') == 7 && ...
     isnan(complexity_index([NaN; Inf])) && complexity_index(v') == 7 / 3;
ci = complexity_index([1 10; 3 Inf; 5 30]);
ok = ok && isequal(ci, [3 20]);
ok = ok && abs(complexity_index(e) - mean(e)) < 1e-12 && abs(complexity_index(e, [], 'sum') - sum(e)) < 1e-9;
[nfail, ntotal] = report(nfail, ntotal, ok, 'complexity_index');

% ---- 8. White noise against the analytic value --------------------------
% For Gaussian white noise the expected SampEn at scale tau is
% -log(erf(r*sqrt(tau)/2)): two independent coarse-grained values differ by
% a normal variable of variance 2/tau (see docs/METHODS.md).  2000 points
% give a rough estimate.
theory = -log(erf(0.15 * sqrt(1:3)' / 2));
ok = all(abs(e(1:3) - theory) ./ theory < 0.05);
[nfail, ntotal] = report(nfail, ntotal, ok, 'white noise within 5% of the analytic value (scales 1-3)');

% ---- 9. Input checking ---------------------------------------------------
bad_calls = { ...
    @() msentropy(), ...
    @() msentropy([], 2, 0.15, 5), ...
    @() msentropy(white, 1.5, 0.15, 5), ...
    @() msentropy(white, -1, 0.15, 5), ...
    @() msentropy(white, 2, 0, 5), ...
    @() msentropy(white, 2, -0.1, 5), ...
    @() msentropy(white, 2, 0.15, 0), ...
    @() msentropy(white, 2, 0.15, [1 2.5]), ...
    @() msentropy(white, 2, 0.15, 5, 'Normalise', true), ...
    @() msentropy(white, 2, 0.15, 5, 'Inclusive'), ...
    @() msentropy(white, 2, 0.15, 5, 'Inclusive', 2), ...
    @() msentropy('abc', 2, 0.15, 5), ...
    @() msentropy(white + 1i, 2, 0.15, 5), ...
    @() spen(white, 2, Inf), ...
    @() coarsegraining(white, 0), ...
    @() coarsegraining(white, 2.5), ...
    @() complexity_index(e, 25), ...
    @() complexity_index(e, [], 'median')};
nerr = 0;
for i = 1:numel(bad_calls)
    try
        bad_calls{i}();
    catch err
        if strncmp(err.identifier, 'msentropy:', 10)
            nerr = nerr + 1;
        end
    end
end
[nfail, ntotal] = report(nfail, ntotal, nerr == numel(bad_calls), ...
    sprintf('invalid input is rejected (%d of %d calls)', nerr, numel(bad_calls)));

fprintf('%d of %d groups passed.\n', ntotal - nfail, ntotal);
if nargout == 0
    if nfail > 0
        error('msentropy:tests', '%d test group(s) failed.', nfail);
    end
    clear nfail
end
end

% -------------------------------------------------------------------------
function x = load_signal(td, name)
fid = fopen(fullfile(td, name), 'r');
x = fscanf(fid, '%f');
fclose(fid);
end

function [nfail, ntotal] = report(nfail, ntotal, ok, label)
ntotal = ntotal + 1;
if ok
    fprintf('  ok    %s\n', label);
else
    nfail = nfail + 1;
    fprintf('  FAIL  %s\n', label);
end
end

function [A, B] = brute_count(y, m, r, inclusive)
% Direct transcription of the definition, one pair of templates at a time.
n = numel(y);
nt = n - m;
A = 0;
B = 0;
for i = 1:nt - 1
    for j = i + 1:nt
        match = true;
        for k = 0:m - 1
            d = abs(y(i + k) - y(j + k));
            if (inclusive && d > r) || (~inclusive && d >= r)
                match = false;
                break
            end
        end
        if match
            B = B + 1;
            d = abs(y(i + m) - y(j + m));
            if (inclusive && d <= r) || (~inclusive && d < r)
                A = A + 1;
            end
        end
    end
end
end
