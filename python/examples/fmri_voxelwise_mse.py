"""Voxel-wise multiscale entropy maps of a 4-D NIfTI file.

    python fmri_voxelwise_mse.py BOLD.nii MASK.nii OUTPREFIX [m r scales]

Computes multiscale entropy for every voxel inside the mask and writes one
map per scale factor plus the mean over scales:

    OUTPREFIX_scale01.nii, OUTPREFIX_scale02.nii, ...
    OUTPREFIX_mean.nii

BOLD is a preprocessed 4-D resting-state image (x, y, z, time) and MASK a 3-D
image on the same grid; voxels greater than zero are analysed.  Voxels outside
the mask, and values that cannot be estimated (inf or nan), are written as
zero.  The mean leaves those values out.

The defaults m = 1, r = 0.35 and scales = 5 are those used in the laboratory's
resting-state fMRI studies of series of about 200 volumes (see
docs/PUBLICATIONS.md).  Requires nibabel.

msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.
"""

import os
import sys

import nibabel as nib
import numpy as np

try:
    from msentropy import __version__, complexity_index, msentropy
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from msentropy import __version__, complexity_index, msentropy


def fmri_voxelwise_mse(boldfile, maskfile, outprefix, m=1, r=0.35, scales=5):
    """Write the maps and return the entropy as an (n_scales, n_voxels) array.

    Voxels are in the order of ``numpy.nonzero(mask)``.
    """
    bold = nib.load(boldfile)
    mask_img = nib.load(maskfile)
    mask = np.asarray(mask_img.dataobj) > 0
    if mask.ndim == 4 and mask.shape[3] == 1:      # a 3-D mask stored as one volume
        mask = mask[..., 0]
    if bold.ndim != 4 or bold.shape[:3] != mask.shape:
        raise ValueError("BOLD must be 4-D and MASK must be a 3-D image on the same grid")

    # One row per voxel inside the mask, one column per volume.
    series = np.asarray(bold.dataobj)[mask].astype(np.float64)
    e, info = msentropy(series, m, r, scales, axis=1, return_info=True)
    ci = complexity_index(e)

    def save(values, name):
        vol = np.zeros(mask.shape, dtype=np.float32)
        vol[mask] = np.where(np.isfinite(values), values, 0.0)
        header = mask_img.header.copy()
        header.set_data_dtype(np.float32)
        header.set_slope_inter(1.0, 0.0)
        header["descrip"] = f"MSE m={m} r={r:.2f} msentropy {__version__}".encode()
        nib.save(nib.Nifti1Image(vol, mask_img.affine, header), name)

    for row, tau in zip(e, info["scales"]):
        save(row, f"{outprefix}_scale{int(tau):02d}.nii")
    save(ci, f"{outprefix}_mean.nii")

    print(f"{series.shape[0]} voxels, {series.shape[1]} volumes, m = {m}, r = {r:.2f}, "
          f"scales {info['scales'].tolist()}: {int((~np.isfinite(e)).sum())} values could not be estimated.")
    return e


if __name__ == "__main__":
    if len(sys.argv) not in (4, 7):
        sys.exit(__doc__)
    extra = (int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) == 7 else ()
    fmri_voxelwise_mse(sys.argv[1], sys.argv[2], sys.argv[3], *extra)
