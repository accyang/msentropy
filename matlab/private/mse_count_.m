function [A, B] = mse_count_(y, m, r, inclusive)
%MSE_COUNT_  Count matching template pairs for sample entropy.
%
%   [A, B] = MSE_COUNT_(Y, M, R, INCLUSIVE) takes a finite real column
%   vector Y of N points and compares the N-M templates that start at
%   points 1 .. N-M.  Two templates match when every pair of corresponding
%   points differs by less than R (or by at most R when INCLUSIVE is true).
%
%     B   number of pairs (i < j) whose templates of length M match
%     A   number of pairs (i < j) whose templates of length M+1 match
%
%   Self-matches are not counted.  This is the counting of Richman and
%   Moorman (2000); the result is exact.
%
%   Method.  Short series are compared in one pairwise matrix.  For longer
%   series the templates are first sorted by their first point.  A template
%   can then only match templates that lie within R of it in the sorted
%   order, so only that band of the pairwise matrix is evaluated, block by
%   block.  Every comparison inside the band is the same floating-point
%   comparison as in the direct method, so the counts are identical.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

A  = 0;
B  = 0;
nt = numel(y) - m;                      % number of templates
if nt < 2
    return
end

if nt <= 300
    % ---- direct method: one nt-by-nt comparison matrix -------------------
    yr = reshape(y, 1, []);
    D  = true(nt, nt);
    for k = 0:m-1
        D = D & within(abs(y(1 + k:nt + k) - yr(1 + k:nt + k)), r, inclusive);
    end
    % The matrix is symmetric with a true diagonal (self-matches).
    B = (nnz(D) - nt) / 2;
    D = D & within(abs(y(1 + m:nt + m) - yr(1 + m:nt + m)), r, inclusive);
    A = (nnz(D) - nt) / 2;
    return
end

% ---- banded method --------------------------------------------------------
% Sort the templates by the first point that is compared (for M = 0 that is
% the only point, and every pair of the empty templates counts towards B).
% T(i, k+1) is point k of the template with the i-th smallest first point.
[~, p] = sort(y(1:nt));
T = zeros(nt, m + 1);
for k = 0:m
    T(:, k + 1) = y(p + k);
end
ys = T(:, 1);
if m == 0
    B = nt * (nt - 1) / 2;
end

target = 1e6;                           % elements per block
w      = nt;                            % band width seen in the last block
jmax   = 1;                             % last sorted position inside the band
i0     = 1;
while i0 <= nt
    blk = max(1, min(floor(target / max(w, 1)), max(128, ceil(w / 2))));
    i1  = min(i0 + blk - 1, nt);
    % Advance the band edge: the last template within R of template i1.
    % All templates beyond it differ from every template of this block by
    % R or more in the first point, so they cannot match.
    if jmax < i1
        jmax = i1;
    end
    if inclusive
        while jmax < nt && ys(jmax + 1) - ys(i1) <= r
            jmax = jmax + 1;
        end
    else
        while jmax < nt && ys(jmax + 1) - ys(i1) < r
            jmax = jmax + 1;
        end
    end
    % Keep the block within memory when the band is suddenly much wider
    % (many identical values).  A band that is wider than needed is harmless.
    nb = i1 - i0 + 1;
    while nb > 1 && nb * (jmax - i0 + 1) > 4 * target
        nb = ceil(nb / 2);
        i1 = i0 + nb - 1;
    end

    % Rows are the templates of this block, columns the templates of the band.
    D = true(nb, jmax - i0 + 1);
    for k = 1:m
        D = D & within(abs(T(i0:i1, k) - T(i0:jmax, k).'), r, inclusive);
    end
    if m > 0
        % The leading nb-by-nb square compares the block with itself: it is
        % symmetric with a true diagonal, so it holds (nnz - nb) / 2 pairs.
        % Every column after it is a different, later template.
        B = B + (nnz(D(:, 1:nb)) - nb) / 2 + nnz(D(:, nb+1:end));
    end
    D = D & within(abs(T(i0:i1, m + 1) - T(i0:jmax, m + 1).'), r, inclusive);
    A = A + (nnz(D(:, 1:nb)) - nb) / 2 + nnz(D(:, nb+1:end));

    w  = jmax - i1 + 1;
    i0 = i1 + 1;
end
end

function tf = within(d, r, inclusive)
if inclusive
    tf = d <= r;
else
    tf = d < r;
end
end
