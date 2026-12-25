function E = fmri_voxelwise_mse(boldfile, maskfile, outprefix, m, r, scales)
%FMRI_VOXELWISE_MSE  Voxel-wise multiscale entropy maps of a 4-D NIfTI file.
%
%   FMRI_VOXELWISE_MSE(BOLDFILE, MASKFILE, OUTPREFIX) computes multiscale
%   entropy for every voxel inside the mask and writes one map per scale
%   factor plus the mean over scales:
%
%       OUTPREFIX_scale01.nii, OUTPREFIX_scale02.nii, ...
%       OUTPREFIX_mean.nii
%
%   BOLDFILE is a preprocessed 4-D resting-state image (x, y, z, time) and
%   MASKFILE a 3-D image on the same grid; voxels greater than zero are
%   analysed.  Voxels outside the mask, and values that cannot be
%   estimated (Inf or NaN), are written as zero.  The mean leaves those
%   values out.
%
%   FMRI_VOXELWISE_MSE(..., M, R, SCALES) sets the parameters.  The
%   defaults M = 1, R = 0.35 and SCALES = 5 are those used in the
%   laboratory's resting-state fMRI studies of series of about 200 volumes
%   (see docs/PUBLICATIONS.md).
%
%   E = FMRI_VOXELWISE_MSE(...) also returns the entropy values as a
%   numel(scales)-by-voxels matrix, voxels in the order of FIND(mask).
%
%   Requires the Image Processing Toolbox (niftiread, niftiinfo, niftiwrite).
%
%   Example
%     addpath('path/to/msentropy-toolbox/matlab');
%     fmri_voxelwise_mse('sub01_rest.nii', 'grey_mask.nii', 'sub01_mse');

%   msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.

if nargin < 4 || isempty(m),      m = 1;      end
if nargin < 5 || isempty(r),      r = 0.35;   end
if nargin < 6 || isempty(scales), scales = 5; end
addpath(fileparts(fileparts(mfilename('fullpath'))));

V = niftiread(boldfile);
maskinfo = niftiinfo(maskfile);
mask = niftiread(maskinfo) > 0;
sz = size(V);
if numel(sz) ~= 4 || ~isequal(sz(1:3), size(mask))
    error('fmri_voxelwise_mse:size', ...
        'BOLDFILE must be 4-D and MASKFILE must be a 3-D image on the same grid.');
end

% One column per voxel inside the mask, one row per volume.
X = reshape(V, [], sz(4));
X = double(X(mask(:), :)).';
clear V

[E, info] = msentropy(X, m, r, scales);
ci = complexity_index(E);

% Write the maps as single-precision images on the grid of the mask.
outinfo = maskinfo;
outinfo.ImageSize = size(mask);                       % 3-D, even if the mask was stored as one volume
outinfo.PixelDimensions = maskinfo.PixelDimensions(1:3);
outinfo.Datatype = 'single';
outinfo.BitsPerPixel = 32;
outinfo.MultiplicativeScaling = 1;
outinfo.AdditiveOffset = 0;
outinfo.Description = sprintf('MSE m=%d r=%.2f msentropy %s', m, r, info.version);
for s = 1:numel(info.scales)
    map = zeros(size(mask), 'single');
    v = E(s, :);
    v(~isfinite(v)) = 0;
    map(mask) = v;
    niftiwrite(map, sprintf('%s_scale%02d.nii', outprefix, info.scales(s)), outinfo);
end
map = zeros(size(mask), 'single');
ci(~isfinite(ci)) = 0;
map(mask) = ci;
niftiwrite(map, sprintf('%s_mean.nii', outprefix), outinfo);

fprintf('%d voxels, %d volumes, m = %d, r = %.2f, scales %s: %d values could not be estimated.\n', ...
    size(X, 2), size(X, 1), m, r, mat2str(info.scales'), nnz(~isfinite(E)));
if nargout == 0
    clear E
end
end
