function [e, A, B] = spen(x, m, r, varargin)
%SPEN  Sample entropy (SampEn) of one or more time series.
%
%   E = SPEN(X, M, R) normalises X to zero mean and unit standard deviation
%   and returns SampEn(M, R) of Richman and Moorman (2000):
%
%       SampEn = -log(A / B)
%
%   where B is the number of pairs of templates of length M that match
%   within the tolerance R, and A is the number of pairs of templates of
%   length M+1 that match.  A template never matches itself.  It is the
%   same as the first value returned by MSENTROPY(X, M, R, 1).
%
%   Inputs
%     X   Vector (one series), or T-by-K matrix whose K columns are
%         separate series.
%     M   Template (pattern) length, an integer >= 0.  Default 2.
%     R   Tolerance as a fraction of the standard deviation of X, R > 0.
%         Default 0.15.
%
%   Outputs
%     E     Sample entropy: a scalar, or a 1-by-K row for matrix input.
%     A, B  The match counts described above (same size as E).
%
%   E = SPEN(..., 'Normalize', false) uses X as given, with R as an
%   absolute tolerance in signal units.
%   E = SPEN(..., 'Inclusive', true) counts a match when the distance is
%   less than or equal to R instead of strictly less than R.
%
%   E is Inf when A = 0 and B > 0, and NaN when B = 0, when X is constant
%   or contains NaN or Inf, or when X has fewer than M+2 points.
%
%   Example
%     x = randn(1000, 1);
%     e = spen(x, 2, 0.15);
%
%   See also MSENTROPY, COARSEGRAINING, COMPLEXITY_INDEX.

%   msentropy toolbox 2.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 1
    error('msentropy:input', 'A time series X is required.');
end
if nargin < 2 || isempty(m), m = 2;    end
if nargin < 3 || isempty(r), r = 0.15; end

opt = mse_options_(varargin);
[x, m, r] = mse_check_(x, m, r, 1);

K = size(x, 2);
e = nan(1, K);
A = zeros(1, K);
B = zeros(1, K);
for k = 1:K
    [e(k), A(k), B(k)] = mse_core_(x(:, k), m, r, 1, opt.normalize, opt.inclusive);
end
end
