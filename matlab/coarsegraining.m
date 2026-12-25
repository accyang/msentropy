function y = coarsegraining(x, tau)
%COARSEGRAINING  Coarse-grain a time series for multiscale analysis.
%
%   Y = COARSEGRAINING(X, TAU) averages consecutive, non-overlapping
%   windows of TAU points:
%
%       Y(j) = mean( X((j-1)*TAU + 1 : j*TAU) ),   j = 1 .. floor(N / TAU)
%
%   Points left over at the end of X (fewer than TAU) are dropped.
%
%   Inputs
%     X     Vector (one series), or T-by-K matrix whose K columns are
%           separate series.
%     TAU   Scale factor, a positive integer.  TAU = 1 returns X.
%
%   Output
%     Y     floor(N / TAU)-by-1 column for vector input, or
%           floor(T / TAU)-by-K for matrix input.
%
%   Example
%     y = coarsegraining((1:10)', 3);      % returns [2; 5; 8]
%
%   See also MSENTROPY, SPEN.

%   msentropy toolbox 2.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 2
    error('msentropy:input', 'COARSEGRAINING needs a series X and a scale factor TAU.');
end
if ~(isnumeric(x) || islogical(x)) || ~isreal(x) || ndims(x) > 2 %#ok<ISMAT>
    error('msentropy:input', 'X must be a real numeric vector or matrix.');
end
if ~isscalar(tau) || ~isnumeric(tau) || ~isfinite(tau) || tau < 1 || tau ~= fix(tau)
    error('msentropy:input', 'TAU must be a positive integer.');
end
x = double(x);
if isvector(x)
    x = x(:);
end
y = mse_coarse_(x, double(tau));
end
