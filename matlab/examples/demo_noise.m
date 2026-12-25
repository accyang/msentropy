%DEMO_NOISE  Multiscale entropy of white noise and of 1/f noise.
%
%   White noise is irregular at the finest scale only: averaging removes
%   its structure, so its entropy falls as the scale factor grows.  1/f
%   noise has structure at every time scale, so its entropy stays roughly
%   level.  The script prints both curves next to the value expected for
%   white noise and draws them.
%
%   Run it from any folder: it adds the toolbox to the path itself.

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(1);
n = 20000;
white = randn(n, 1);

% 1/f noise: divide the spectrum of white noise by the square root of the
% frequency.  The divisor is symmetric, so the inverse transform is real.
f = [1; (1:n/2)'; (n/2-1:-1:1)'];
pink = real(ifft(fft(randn(n, 1)) ./ sqrt(f)));

m = 2;
r = 0.15;
S = 20;
e_white = msentropy(white, m, r, S);
e_pink  = msentropy(pink,  m, r, S);

% Two independent coarse-grained values of unit-variance white noise differ
% by a normal variable of variance 2/tau, so the chance that they lie
% within r of each other is erf(r*sqrt(tau)/2).
expected = -log(erf(r * sqrt((1:S)') / 2));

fprintf('scale   white noise   expected   1/f noise\n');
fprintf('%4d %12.3f %11.3f %11.3f\n', [1:S; e_white'; expected'; e_pink']);
fprintf('mean over scales 1-%d: white %.3f, 1/f %.3f\n', S, ...
    complexity_index(e_white), complexity_index(e_pink));

figure;
plot(1:S, e_white, 'o-', 1:S, expected, 'k--', 1:S, e_pink, 's-');
xlabel('Scale factor');
ylabel(sprintf('Sample entropy (m = %d, r = %.2f)', m, r));
legend('White noise', 'White noise, expected', '1/f noise', 'Location', 'northeast');
title('Multiscale entropy of simulated noise');
