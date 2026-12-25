function [x, m, r, scales] = mse_check_(x, m, r, scales)
%MSE_CHECK_  Validate and standardise the inputs of MSENTROPY and SPEN.
%
%   Returns X as a double T-by-K matrix (a vector becomes one column), M
%   and R as doubles, and SCALES as a column of scale factors (a scalar S
%   becomes 1..S).

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

if ~(isnumeric(x) || islogical(x)) || ~isreal(x) || ndims(x) > 2 %#ok<ISMAT>
    error('msentropy:input', 'X must be a real numeric vector or matrix.');
end
if isempty(x)
    error('msentropy:input', 'X is empty.');
end
x = double(x);
if isvector(x)
    x = x(:);
end

if ~isnumeric(m) || ~isscalar(m) || ~isfinite(m) || m < 0 || m ~= fix(m)
    error('msentropy:input', 'M must be an integer greater than or equal to 0.');
end
m = double(m);

if ~isnumeric(r) || ~isscalar(r) || ~isfinite(r) || r <= 0
    error('msentropy:input', 'R must be a positive number.');
end
r = double(r);

if ~isnumeric(scales) || isempty(scales) || ~isvector(scales) || ...
        any(~isfinite(scales(:))) || any(scales(:) < 1) || any(scales(:) ~= fix(scales(:)))
    error('msentropy:input', ...
        'SCALES must be a positive integer or a vector of positive integers.');
end
scales = double(scales(:));
if isscalar(scales)
    scales = (1:scales).';
end
end
