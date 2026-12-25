function ci = complexity_index(e, rows, method)
%COMPLEXITY_INDEX  Summarise a multiscale entropy curve over scales.
%
%   CI = COMPLEXITY_INDEX(E) returns the mean of the entropy values in E
%   over all scales.  E is the output of MSENTROPY: a vector (one curve) or
%   an S-by-K matrix with one curve per column, in which case CI is 1-by-K.
%   Values that are Inf or NaN are left out of the mean.  CI is NaN when no
%   value is finite.
%
%   CI = COMPLEXITY_INDEX(E, ROWS) uses only the listed rows of E.  When E
%   was computed for scale factors 1..S, ROWS are the scale factors.
%
%   CI = COMPLEXITY_INDEX(E, ROWS, 'sum') returns the sum over scales
%   instead of the mean.  The sum is NaN when any selected value is Inf or
%   NaN, because leaving values out would bias a sum.
%
%   Examples
%     e  = msentropy(x, 2, 0.15, 20);
%     ci = complexity_index(e);              % mean over scales 1-20
%     short = complexity_index(e, 1:5);      % mean over scales 1-5
%     long  = complexity_index(e, 6:20);     % mean over scales 6-20
%     area  = complexity_index(e, [], 'sum');% sum over scales 1-20
%
%   See also MSENTROPY.

%   msentropy toolbox 2.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

if nargin < 1 || ~isnumeric(e) || ~isreal(e) || ndims(e) > 2 %#ok<ISMAT>
    error('msentropy:input', 'E must be a real numeric vector or matrix.');
end
if isvector(e)
    e = e(:);
end
if nargin < 2 || isempty(rows)
    rows = 1:size(e, 1);
end
if nargin < 3 || isempty(method)
    method = 'mean';
end
if ~isnumeric(rows) || any(rows(:) < 1) || any(rows(:) ~= fix(rows(:))) || any(rows(:) > size(e, 1))
    error('msentropy:input', 'ROWS must be row numbers of E (1 to %d).', size(e, 1));
end
if ~(ischar(method) || (isstring(method) && isscalar(method)))
    error('msentropy:input', 'METHOD must be ''mean'' or ''sum''.');
end

v  = e(rows(:), :);
ok = isfinite(v);
switch lower(char(method))
    case 'mean'
        v(~ok) = 0;
        n  = sum(ok, 1);
        ci = sum(v, 1) ./ n;          % 0/0 gives NaN when nothing is finite
    case 'sum'
        ci = sum(v, 1);
        ci(~all(ok, 1)) = NaN;
    otherwise
        error('msentropy:input', 'METHOD must be ''mean'' or ''sum''.');
end
end
