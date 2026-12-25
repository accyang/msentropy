function [e, A, B, mu, sd] = mse_core_(x, m, r, scales, normalize, inclusive)
%MSE_CORE_  Multiscale entropy of one series (no input checking).
%
%   X is a real column vector, SCALES a column of scale factors.  Returns
%   the entropy E and the match counts A and B for each scale, and the mean
%   and standard deviation of X.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

S  = numel(scales);
e  = nan(S, 1);
A  = zeros(S, 1);
B  = zeros(S, 1);
mu = NaN;
sd = NaN;

if numel(x) < 2 || any(~isfinite(x))
    return                              % nothing can be estimated
end
mu = mean(x);
sd = std(x);

if normalize
    % The same two operations, in the same order, as earlier releases.
    y = x - mu;
    y = y / std(y);
    if any(~isfinite(y))
        return                          % constant series
    end
else
    y = x;
end

for s = 1:S
    c = mse_coarse_(y, scales(s));
    [A(s), B(s)] = mse_count_(c, m, r, inclusive);
    if B(s) > 0
        if A(s) > 0
            e(s) = -log(A(s) / B(s));
        else
            e(s) = Inf;
        end
    end
end
end
