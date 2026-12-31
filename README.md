# msentropy — multiscale entropy for MATLAB and Python

| | |
|---|---|
| Version | 2.0.0 |
| Released | 25 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/msentropy> |
| Web page | <https://precisionpsychiatry.org/tools/multiscale-entropy/> |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

Multiscale entropy (MSE) measures how irregular a signal is at a range of time
scales. It was introduced by Costa, Goldberger and Peng (2002) and is used to
quantify the complexity of EEG, fMRI and heart-rate recordings. This toolbox
computes it in MATLAB and in Python, with the same function names and the same
results in both.

## Functions

| Function | What it returns |
|---|---|
| `msentropy(x, m, r, scales)` | Sample entropy of `x` at each scale factor: the MSE curve |
| `spen(x, m, r)` | Sample entropy of `x` (scale 1 only). Python also accepts the name `sampen` |
| `coarsegraining(x, tau)` | `x` averaged in consecutive windows of `tau` points. Python also accepts `coarsegrain` |
| `complexity_index(e, scales, method)` | Mean (or sum) of an MSE curve over chosen scales |

`m` is the template length, `r` the tolerance as a fraction of the standard
deviation of `x`, and `scales` the largest scale factor (or a list of scale
factors). The defaults are `m = 2`, `r = 0.15` and 20 scales.

## Install

**MATLAB.** Add the `matlab` folder to the path. No other toolbox is needed
for the four functions.

```matlab
addpath('path/to/msentropy-toolbox/matlab');
```

**Python.** Install from the toolbox folder. Python 3.9 or later and NumPy are
required.

```bash
pip install .            # NumPy only
pip install ".[fast]"    # also installs Numba, much faster for long recordings
```

## Quick start

MATLAB:

```matlab
x = randn(5000, 1);

e = msentropy(x, 2, 0.15, 20);          % 20-by-1 curve, scales 1 to 20
[e, info] = msentropy(x, 2, 0.15, 20);  % info.A and info.B hold the match counts
s = spen(x, 2, 0.15);                   % sample entropy alone

E = msentropy(X, 1, 0.35, 5);           % X is time-by-series: one curve per column
ci = complexity_index(E);               % mean over scales, one value per series
```

Python:

```python
import numpy as np
from msentropy import msentropy, spen, complexity_index

x = np.random.default_rng(0).standard_normal(5000)

e = msentropy(x, 2, 0.15, 20)                           # array of 20 values
e, info = msentropy(x, 2, 0.15, 20, return_info=True)   # info["A"], info["B"]
s = spen(x, 2, 0.15)

E = msentropy(X, 1, 0.35, 5, axis=0)     # X is time-by-series (any number of dimensions)
ci = complexity_index(E)
```

Two examples are included for each language: `demo_noise` (white noise and 1/f
noise, with the value expected for white noise) and `fmri_voxelwise_mse`
(entropy maps from a 4-D NIfTI file and a mask).

## Settings used in the laboratory's studies

| Signal | Typical length | `m` | `r` | Scales |
|---|---|---|---|---|
| Resting-state fMRI (BOLD) | about 200 volumes | 1 | 0.35 | 1-5 |
| EEG | 10 s at 256 Hz and longer | 2 | 0.15 | 1-20 |
| Heart rate (RR intervals) | 2 hours | 2 | 0.15 | 1-20 |

The source of each row, and the settings of every study, are in
[docs/PUBLICATIONS.md](docs/PUBLICATIONS.md). How to choose settings for your
own data is discussed in [docs/METHODS.md](docs/METHODS.md).

## Reading the output

- `Inf` means that some templates of length `m` matched but none of length
  `m + 1` did.
- `NaN` means that no templates matched at all, that the series is constant or
  contains NaN or infinity, or that too few points remain at that scale.

Both usually mean that the series is too short for that scale with the chosen
`m` and `r`. `complexity_index` leaves these values out of a mean. The match
counts in `info` show how much data each estimate rests on.

## If you used the earlier release

The earlier MATLAB files (`msentropy.m`, `spen.m`, `coarsegraining.m`, with no
version number) are replaced by this release.

- The function names and arguments are unchanged, so existing scripts run as
  they are.
- The results are unchanged: identical bit for bit in every comparison made
  for this release.
- `sampenc.m` is no longer needed. Remove the old folder from the MATLAB path
  so that the old `msentropy.m` does not shadow the new one.
- Differences in behaviour are listed in [CHANGELOG.md](CHANGELOG.md).

The WFDB Toolbox for MATLAB has its own function called `msentropy`, with
different arguments. If both are installed, run `which -all msentropy` and put
this toolbox first on the path.

## Validation

Release 2.0.0 was checked on 25 December 2026:

- **Against the earlier release.** Identical results, bit for bit, for 118
  values from synthetic series and 228,600 values from recorded heart-rate,
  fMRI and EEG series.
- **MATLAB against Python.** Identical match counts and identical entropy
  values for 322,140 values from the same recordings.
- **Against the definition.** Exact agreement with a pair-by-pair count in 673
  cases, including data with many tied values.
- **Against theory.** White noise within 3% of the expected value at scales
  1-10 for a series of 20,000 points.

It is also faster than the earlier release: 1.7 to 7 times in MATLAB on the
recordings used for these checks.

Tested with MATLAB R2026a and with Python 3.12 (NumPy 2.4, Numba 0.65) on
Windows. The MATLAB code uses no feature newer than R2016b, but older releases
were not run. Details, and what was not tested, are in
[docs/VALIDATION.md](docs/VALIDATION.md). To run the self-tests:

```matlab
addpath('path/to/msentropy-toolbox/matlab/tests');
run_tests
```

```bash
cd python
python -m unittest discover -s tests
```

## How to cite

Please cite the method, and name the toolbox and its version so that others
can reproduce your analysis.

The method:

- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of complex
  physiologic time series. *Phys Rev Lett*. 2002;89(6):068102.
  [doi:10.1103/PhysRevLett.89.068102](https://doi.org/10.1103/PhysRevLett.89.068102)
- Costa M, Goldberger AL, Peng CK. Multiscale entropy analysis of biological
  signals. *Phys Rev E*. 2005;71(2):021906.
  [doi:10.1103/PhysRevE.71.021906](https://doi.org/10.1103/PhysRevE.71.021906)
- Richman JS, Moorman JR. Physiological time-series analysis using approximate
  entropy and sample entropy. *Am J Physiol Heart Circ Physiol*.
  2000;278(6):H2039-H2049.
  [doi:10.1152/ajpheart.2000.278.6.H2039](https://doi.org/10.1152/ajpheart.2000.278.6.H2039)

The toolbox:

> Yang AC. msentropy: multiscale entropy toolbox for MATLAB and Python,
> version 2.0.0. Laboratory of Precision Psychiatry, National Yang Ming Chiao
> Tung University and Taipei Veterans General Hospital; 2026.
> https://precisionpsychiatry.org/tools/

If you follow the laboratory's settings, please also cite the laboratory's
work for your kind of signal:

- fMRI: Yang AC, Huang CC, Yeh HL, Liu ME, Hong CJ, et al. Complexity of
  spontaneous BOLD activity in default mode network is correlated with
  cognitive function in normal male elderly: a multiscale entropy analysis.
  *Neurobiol Aging*. 2013;34(2):428-438.
  [doi:10.1016/j.neurobiolaging.2012.05.004](https://doi.org/10.1016/j.neurobiolaging.2012.05.004)
- fMRI: Yang AC, Tsai SJ, Lin CP, Peng CK. A strategy to reduce bias of
  entropy estimates in resting-state fMRI signals. *Front Neurosci*.
  2018;12:398. [doi:10.3389/fnins.2018.00398](https://doi.org/10.3389/fnins.2018.00398)
- EEG: Yang AC, Wang SJ, Lai KL, Tsai CF, Yang CH, et al. Cognitive and
  neuropsychiatric correlates of EEG dynamic complexity in patients with
  Alzheimer's disease. *Prog Neuropsychopharmacol Biol Psychiatry*.
  2013;47:52-61. [doi:10.1016/j.pnpbp.2013.07.022](https://doi.org/10.1016/j.pnpbp.2013.07.022)
- Heart rate: Cheng D, Tsai SJ, Hong CJ, Yang AC. Reduced physiological
  complexity in robust elderly adults with the APOE ε4 allele. *PLoS One*.
  2009;4(11):e7733.
  [doi:10.1371/journal.pone.0007733](https://doi.org/10.1371/journal.pone.0007733)

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## Licence

Copyright 2026 National Yang Ming Chiao Tung University and Taipei Veterans
General Hospital. The toolbox is released under the
[BSD 3-Clause License](LICENSE): it may be used, changed and redistributed, in
source or binary form and for any purpose, provided that the copyright notice
and the licence text are kept. The names of the copyright holders and
contributors may not be used to promote derived products without permission.

All code in this release was written for it. No third-party code is included.

## Contact

Questions and bug reports: <https://precisionpsychiatry.org/contact/>

## Contents

```
README.md  LICENSE  CITATION.cff  CHANGELOG.md  VERSION  pyproject.toml
matlab/      msentropy.m  spen.m  coarsegraining.m  complexity_index.m
             private/  examples/  tests/
python/      src/msentropy/  examples/  tests/
testdata/    test signals and reference values shared by both languages
docs/        METHODS.md  PUBLICATIONS.md  VALIDATION.md
```
