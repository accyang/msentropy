function [e, info] = msentropy(x, m, r, scales, varargin)
%MSENTROPY  Multiscale entropy (MSE) of one or more time series.
%
%   E = MSENTROPY(X, M, R, SCALES) returns the sample entropy of X at each
%   scale factor, following Costa, Goldberger and Peng (2002, 2005):
%
%     1. X is normalised to zero mean and unit standard deviation.
%     2. For each scale factor TAU, the series is coarse-grained by
%        averaging consecutive, non-overlapping windows of TAU points.
%     3. Sample entropy SampEn(M, R) is computed on each coarse-grained
%        series.  The tolerance is not rescaled: R stays a fraction of the
%        standard deviation of the ORIGINAL series at every scale.
%
%   Inputs
%     X       Vector (one series), or T-by-K matrix whose K columns are
%             separate series of T points.
%     M       Template (pattern) length, an integer >= 0.  Default 2.
%     R       Tolerance as a fraction of the standard deviation of X,
%             R > 0.  Default 0.15.
%     SCALES  A scalar S computes scale factors 1..S (the "factor" argument
%             of earlier releases).  A vector lists the scale factors to
%             compute.  Default 20.
%
%   Outputs
%     E       numel(scales)-by-1 column of entropy values, or
%             numel(scales)-by-K for matrix input.
%     INFO    Structure with the fields
%               scales   scale factors, one per row of E
%               npoints  number of points in each coarse-grained series
%               A, B     number of matching template pairs of length M+1
%                        and M at each scale (same size as E)
%               m, r, normalize, inclusive   the settings used
%               mean, sd mean and standard deviation of each input series
%               version  toolbox version
%
%   E = MSENTROPY(..., 'Name', value) sets options:
%     'Normalize'  true (default) or false.  With false the series is used
%                  as given and R is an absolute tolerance in signal units.
%     'Inclusive'  false (default) or true.  With false two templates match
%                  when their distance is LESS THAN R, as in every earlier
%                  release of this toolbox.  With true they match when the
%                  distance is less than OR EQUAL TO R, the rule of some
%                  other programs.  The two differ only when a distance
%                  equals R exactly.
%
%   Values that cannot be estimated
%     Inf   no pair of templates of length M+1 matched (A = 0, B > 0)
%     NaN   no pair of templates of length M matched (B = 0); the series is
%           constant or contains NaN or Inf; or the coarse-grained series
%           has fewer than M+2 points.
%
%   Examples
%     x = randn(5000, 1);
%     e = msentropy(x, 2, 0.15, 20);      % EEG / heart-rate convention
%     e = msentropy(bold, 1, 0.35, 5);    % short resting-state fMRI series
%     [e, info] = msentropy(x);           % defaults, with match counts
%
%   Results are numerically identical to msentropy.m of the earlier,
%   unversioned release for the same X, M, R and scale factors.
%
%   Note: the WFDB Toolbox for MATLAB also ships a function called
%   msentropy, with different arguments.  Run "which -all msentropy" if
%   both are installed, and put this toolbox first on the path.
%
%   See also SPEN, COARSEGRAINING, COMPLEXITY_INDEX.

%   msentropy toolbox 2.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 1
    error('msentropy:input', 'A time series X is required.');
end
if nargin < 2 || isempty(m),      m = 2;       end
if nargin < 3 || isempty(r),      r = 0.15;    end
if nargin < 4 || isempty(scales), scales = 20; end

opt = mse_options_(varargin);
[x, m, r, scales] = mse_check_(x, m, r, scales);

K = size(x, 2);
S = numel(scales);
e  = nan(S, K);
A  = zeros(S, K);
B  = zeros(S, K);
mu = nan(1, K);
sd = nan(1, K);
for k = 1:K
    [e(:, k), A(:, k), B(:, k), mu(k), sd(k)] = ...
        mse_core_(x(:, k), m, r, scales, opt.normalize, opt.inclusive);
end

if nargout > 1
    info = struct( ...
        'scales',    scales, ...
        'npoints',   floor(size(x, 1) ./ scales), ...
        'A',         A, ...
        'B',         B, ...
        'm',         m, ...
        'r',         r, ...
        'normalize', opt.normalize, ...
        'inclusive', opt.inclusive, ...
        'mean',      mu, ...
        'sd',        sd, ...
        'version',   mse_version_());
end
end
