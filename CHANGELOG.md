# Changelog

## 2.0.0 — 2026-12-25

First versioned release. It replaces the earlier MATLAB files, which carried no
version, date, licence or citation.

### Same numbers

- For the same series, *m*, *r* and scale factors, `msentropy`, `spen` and
  `coarsegraining` return the values of the earlier release. This was checked
  bit for bit on synthetic series and on recorded heart-rate, fMRI and EEG
  series; see [docs/VALIDATION.md](docs/VALIDATION.md).

### Added

- A Python package, `msentropy`, with the same functions and the same results
  as the MATLAB code.
- A second output of `msentropy` (MATLAB) and `return_info` (Python) with the
  match counts *A* and *B*, the number of points at each scale and the
  settings used.
- Default settings (*m* = 2, *r* = 0.15, 20 scales), a list of scale factors
  as an alternative to the largest scale, and matrix input with one series per
  column (MATLAB) or along any axis (Python).
- Options `Normalize` and `Inclusive`.
- `complexity_index`: mean or sum of the curve over chosen scales.
- Self-tests for both languages with shared reference values, two examples
  (simulated noise; voxel-wise maps from a 4-D NIfTI file), and the documents
  in `docs/`.
- Licence, citation file and this changelog.

### Changed

- Sample entropy is counted by code written for this release. The third-party
  file `sampenc.m`, which earlier releases called, is no longer needed and is
  not distributed.
- Counting is faster, most of all for long recordings, and still exact.
- Input is converted to double precision. Earlier releases computed in the
  class of the input, so single-precision input can now give results that
  differ in the last digits.
- A scale factor larger than the series, or a series containing NaN or
  infinity, now gives `NaN` with no error.
- Invalid arguments are reported with an error message.

### Not included

- `entropy_decomposition.m` from the laboratory's working folder. It depends on
  Hilbert-Huang transform code that is outside this toolbox.

## Earlier release (no version number)

MATLAB files dated 2009 to 2019: `msentropy.m`, `coarsegraining.m` and
`spen.m`, which called the third-party `sampenc.m`.
