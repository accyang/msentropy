function y = mse_coarse_(x, tau)
%MSE_COARSE_  Coarse-grain the columns of X by a factor TAU (no checking).
%
%   The TAU points of each window are added one after another, in order,
%   and the total is divided by TAU.  Keeping this order makes the result
%   identical, bit for bit, to coarsegraining.m of earlier releases and to
%   the Python implementation.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

nb = floor(size(x, 1) / tau);
y  = zeros(nb, size(x, 2));
if nb == 0
    return
end
last = (nb - 1) * tau;
for j = 1:tau
    y = y + x(j:tau:last + j, :);
end
y = y / tau;
end
