# Validation of release 2.0.0

Checks run on 25 December 2026 on one computer: Windows 10, 8 cores (16 threads); MATLAB
R2026a (Update 5); Python 3.12.10 with NumPy 2.4.6 and Numba 0.65.1.

## Result

| Check | Outcome |
|---|---|
| Release 2.0.0 (MATLAB) against the earlier release | Identical bit for bit: 118 values from synthetic series and 228,600 values from recorded series |
| MATLAB against Python | Identical match counts and identical entropy values: 322,140 values from recorded series |
| Against the definition | Exact agreement with a pair-by-pair count in 673 cases |
| Against theory | White noise within 3% of the expected value at scales 1-10 |
| "Less than" against "less than or equal to" | No difference in 228,580 values from recorded series |
| The fMRI example in both languages | Six maps identical voxel for voxel |
| Python package | Builds, installs into a clean environment and passes its tests there |

## 1. Same numbers as the earlier release

The earlier release (`msentropy.m`, `coarsegraining.m` and the third-party
`sampenc.m`, as kept in the laboratory's working folder) and release 2.0.0
were run in the same MATLAB session on the same input. Results were compared
with `isequaln`, which requires every bit to agree.

| Data | Series | Settings | Values | Identical |
|---|---|---|---|---|
| Synthetic test signals in `testdata/` (white noise, 1/f noise, AR(1), logistic map, integer series) | 11 cases | *m* = 0-3, *r* = 0.05-0.35, up to 20 scales | 118, of which 5 are `Inf` and 3 `NaN` | yes |
| RR intervals, first 10,000 beats of each recording | 92 | *m* = 2, *r* = 0.15, scales 1-20 | 1,840 | yes |
| RR intervals, one whole recording of 72,797 beats | 1 | same | 20 | yes |
| fMRI regional time series, 195 volumes | 36,000 | *m* = 1, *r* = 0.35, scales 1-5 | 180,000 | yes |
| EEG, 2,562 points per channel | 2,337 | *m* = 2, *r* = 0.15, scales 1-20 | 46,740 | yes |

The synthetic cases and their expected values are distributed in `testdata/`
and are checked by the self-tests of both languages.

## 2. MATLAB and Python agree

Release 2.0.0 was run in MATLAB and in Python on the same arrays. The match
counts *A* and *B* were equal everywhere, and so was every entropy value, bit
for bit.

| Data | Series | Values |
|---|---|---|
| RR intervals, first 10,000 beats | 92 | 1,840 |
| RR intervals, whole recordings of 4,826 to 72,797 beats | 4 | 80 |
| fMRI regional time series | 36,000 | 180,000 |
| EEG, three epochs per participant | 7,011 | 140,220 |

In Python the Numba and NumPy back ends were also compared with each other on
subsets of the fMRI and EEG data, and gave the same counts.

Bit-for-bit equality between the two languages is not guaranteed in general
(see section 6 of [METHODS.md](METHODS.md)); it is what was observed here.

## 3. The counts follow the definition

Match counts were compared with a direct count that examines one pair of
templates at a time. The cases cover *m* = 0 to 3, both tolerance rules,
continuous data, integer data with many exactly tied distances, and series
short and long enough to exercise both counting methods and several block
sizes. All agreed: 145 cases in MATLAB and 528 in Python.

## 4. White noise

`examples/demo_noise` computes the curve of a 20,000-point Gaussian white-noise
series with *m* = 2, *r* = 0.15, next to the expected value −ln erf(*r*√τ/2).
In MATLAB (random seed 1) the estimate was 2.469 against 2.471 at scale 1,
1.684 against 1.674 at scale 5 and 1.371 against 1.337 at scale 10: within 3%
at scales 1-10. At scale 20, where 1,000 points remain, it was 1.075 against
1.009. The curve of 1/f noise stayed between 1.73 and 1.87 at all 20 scales.

## 5. The two tolerance rules on recorded data

Counting a match at "less than *r*" (the default) or at "less than or equal to
*r*" gave the same counts for every one of the 228,580 values of the RR, fMRI
and EEG sets in section 1. Ties at exactly *r* did not occur after
normalisation, including in the RR intervals, which are whole numbers of
milliseconds.

## 6. Examples and packaging

- `fmri_voxelwise_mse` was run in MATLAB and in Python on one 4-D resting-state
  image (61 × 73 × 61 voxels, 195 volumes) with a grey-matter mask of 55,749
  voxels. The five scale maps and the mean map were identical between the two
  languages. For 17 voxels the entropy could not be estimated at any scale.
- The Python package was built as a wheel, installed into a fresh virtual
  environment and tested there: 12 tests passed.

## 7. Plausibility on recorded data

These runs show that the toolbox gives the patterns described for the method.
They are not a replication of any study: recordings were analysed as stored,
with no removal of outliers or trends, and no statistical test was applied.

**RR intervals**, whole recordings, *m* = 2, *r* = 0.15. Group means of the
entropy at selected scales, and of the sum over scales 1-20:

| Group (as labelled in the archive) | n | Scale 1 | Scale 5 | Scale 10 | Scale 20 | Sum, scales 1-20 (mean ± SD) |
|---|---|---|---|---|---|---|
| Young | 20 | 1.657 | 1.626 | 1.594 | 1.665 | 32.57 ± 5.97 |
| Elderly | 20 | 1.498 | 1.614 | 1.723 | 1.719 | 33.41 ± 4.06 |
| Congestive heart failure | 43 | 0.457 | 0.433 | 0.508 | 0.566 | 9.99 ± 7.03 |
| Atrial fibrillation | 9 | 2.187 | 1.725 | 1.432 | 1.142 | 30.02 ± 1.30 |

Entropy in atrial fibrillation was highest at scale 1 and fell steadily with
scale, as it does for white noise. Entropy in heart failure was low at every
scale. Both are in line with the description of these conditions by Costa et
al. (2002). The elderly group was lower than the young group at scales 1 to 3
and not at coarser scales; these recordings are short (about 7,000 beats) and
were not cleaned.

**EEG**, *m* = 2, *r* = 0.15, mean over 19 channels and three epochs per
participant (15 controls, 108 patients with dementia). The patient group had
lower entropy than the control group at scales 1 to 10 and higher entropy at
scales 11 to 20. Lower entropy at short scales and higher entropy at long
scales is the pattern reported for Alzheimer's disease by Yang et al. (2013)
and Fan et al. (2018).

## 8. Speed

Seconds on the test computer. MATLAB may use several cores for these
operations; the Python code uses one.

| Data | Earlier release | 2.0.0, MATLAB | 2.0.0, Python with Numba | 2.0.0, Python with NumPy only |
|---|---|---|---|---|
| fMRI: 36,000 series of 195 points, scales 1-5 | 13.2 | 7.6 | 4.3 | about 13 |
| EEG: 2,337 series of 2,562 points, scales 1-20 | 79.5 | 34.7 | about 8 | about 56 |
| RR: 92 recordings of 10,000 beats, scales 1-20 | 47.9 | 14.2 | 6.5 | about 25 |
| RR: one recording of 72,797 beats, scales 1-20 | 25.1 | 3.6 | 3.4 | 8.5 |

Figures marked "about" were measured on a different number of series and
scaled.

## 9. Not tested

- MATLAB releases other than R2026a. The code uses no feature newer than
  R2016b, but older releases were not run. Octave was not tried.
- Python versions other than 3.12, and operating systems other than Windows.
- Agreement with the PhysioNet `mse` program or any other third-party
  implementation.
- Single-precision input in the earlier release, which computed in single
  precision; release 2.0.0 always computes in double precision.
