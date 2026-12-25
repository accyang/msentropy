# Methods

What the toolbox computes, the choices built into it, and how to set its
parameters. Full references are in [PUBLICATIONS.md](PUBLICATIONS.md).

## 1. What is computed

Multiscale entropy (Costa, Goldberger and Peng, 2002, 2005) has three steps.

**Normalise.** The series *x* of *N* points is centred and divided by its
standard deviation (with *N* − 1 in the denominator), giving *y*.

**Coarse-grain.** For each scale factor τ, consecutive non-overlapping windows
of τ points are averaged:

    y(τ)[j] = (1/τ) · ( y[(j−1)τ + 1] + … + y[jτ] ),   j = 1 … floor(N/τ)

Points left over at the end are dropped. Scale 1 is the normalised series
itself.

**Sample entropy.** For a series *u* of *n* points, take the *n* − *m*
templates of length *m* that start at points 1 … *n* − *m*. Two templates match
when every pair of corresponding points differs by less than *r*. Let

- *B* = number of pairs of templates (i < j) that match over *m* points,
- *A* = number of those pairs that still match when one more point is added.

Then SampEn(*m*, *r*) = −ln(*A* / *B*) (Richman and Moorman, 2000). A template
is never compared with itself. Low values mean that patterns of *m* points
tend to be followed by the same next point (a regular signal); high values
mean that they do not.

The multiscale entropy curve is SampEn(*m*, *r*) of *y*(τ) for each τ.

## 2. Choices built into the toolbox

**The tolerance is fixed.** *r* is a fraction of the standard deviation of the
original series and is not recomputed for the coarse-grained series. This is
the method of Costa et al. Averaging reduces the variance of a series, more so
for an uncorrelated series than for a positively correlated one, so the entropy
at coarser scales reflects how variance changes with scale as well as how
regular the series is. Nikulin and Brismar (2004) commented on this property of
the method.
To use a tolerance in raw units, or a series you have normalised yourself, set
`Normalize` (MATLAB) or `normalize` (Python) to false.

**A match needs a distance strictly less than *r*.** Every earlier release of
this toolbox used "less than", and this release keeps it so that published
numbers stay reproducible. Some other programs count a match when the distance
is less than or equal to *r*; set `Inclusive`/`inclusive` to true for that
rule. The two rules give different counts only when a distance equals *r*
exactly. After normalisation this practically never happens, even for integer
data such as RR intervals in milliseconds.

**Values that cannot be estimated are not replaced.**

| Result | Meaning |
|---|---|
| `Inf` | Some templates of length *m* matched but none of length *m* + 1 (*A* = 0, *B* > 0) |
| `NaN` | No templates of length *m* matched (*B* = 0); or the series is constant, or contains NaN or infinity; or the coarse-grained series has fewer than *m* + 2 points |

No substitute value is written in their place. `complexity_index` leaves them
out of a mean, as the laboratory's analysis scripts did.

**Input is converted to double precision.** Earlier releases computed in the
class of the input, so single-precision input could give results that differ
in the last digits.

## 3. Choosing *m*, *r* and the scales

The estimate needs enough matches to be stable. The number of points falls to
*N*/τ at scale τ, so the largest usable scale depends on the length of the
recording. The settings below are those of the laboratory's published studies;
[PUBLICATIONS.md](PUBLICATIONS.md) gives the source of each.

| Signal | Typical length | *m* | *r* | Scales | Summary used |
|---|---|---|---|---|---|
| Resting-state fMRI (BOLD) | about 200 volumes | 1 | 0.35 | 1-5 | mean over scales; slope across scales |
| EEG | 10 s at 256 Hz (2,560 points) and longer | 2 | 0.15 | 1-20 | per scale; short and long scales |
| Heart rate (RR intervals) | 2 hours | 2 | 0.15 | 1-20 | sum over scales |

For short fMRI series, Yang, Tsai, Lin and Peng (2018) measured the error of
the estimate in 354 adults with 195 volumes each. They report that:

- *m* = 1 with *r* between 0.20 and 0.45 gave reliable estimates for the mean
  over scales 1-5, with the lowest error at *r* = 0.30;
- larger *m* needed a larger *r*: at scale 1 (195 points) their error
  criterion was met from *r* = 0.05 for *m* = 1, from *r* = 0.25 for *m* = 2
  and from *r* = 0.35 for *m* = 3;
- at scale 5, where 39 points remain, no setting met their error criterion on
  its own.

Whatever the signal, look at the match counts returned with the entropy
(`info.A` and `info.B`). An estimate that rests on a handful of matches is
unstable, and `Inf` or `NaN` at the coarser scales means the series is too
short for those scales with the chosen *m* and *r*.

Because the tolerance is tied to the standard deviation, anything that inflates
the standard deviation (artefacts, ectopic beats, slow drifts) widens the
tolerance for the rest of the recording and lowers the entropy. Clean the
series first.

## 4. A check you can run: white noise

For Gaussian white noise the expected value is known. After normalisation the
coarse-grained values at scale τ are independent with variance 1/τ, so two of
them differ by a normal variable with variance 2/τ, and the chance that they
lie within *r* of each other is erf(*r*√τ / 2). Successive points are
independent, so this is also the conditional probability *A*/*B*:

    SampEn(τ) = −ln erf( r √τ / 2 )

With *r* = 0.15 this gives 2.471 at scale 1 and 1.009 at scale 20: the entropy
of white noise falls as the scale grows. For 1/f noise it stays roughly level.
`examples/demo_noise` prints both curves next to this formula.

## 5. How the counting is done

Counting matches by comparing every pair of templates takes time proportional
to the square of the series length. The toolbox counts exactly, without
approximation, in one of two ways:

- **Short series** are compared in a single pairwise matrix.
- **Longer series** are first sorted by the first point of each template. A
  template can then match only the templates that lie within *r* of it in the
  sorted order, so only that band is compared. Every comparison is the same
  floating-point comparison as in the direct method, so the counts are
  identical.

In Python, the counting runs in compiled code when Numba is installed
(`pip install numba`); the first call then takes a second or two to compile.
Without Numba the same counts are obtained with NumPy, more slowly.

## 6. Agreement between MATLAB and Python

Both implementations perform the same operations in the same order. Coarse-
graining adds the points of each window one after another, so the coarse-
grained series are identical bit for bit. The match counts *A* and *B* are
integers and were identical in every comparison made for this release; see
[VALIDATION.md](VALIDATION.md). In those comparisons the entropy values were
identical bit for bit as well. That is not guaranteed in general: the two
languages need not round the mean, the standard deviation and the logarithm in
exactly the same way, so a difference in the last digits is possible.

## 7. Other software

The PhysioNet `mse` program (Goldberger et al., 2000) is the reference
implementation by the authors of the method. This release was not compared
with it side by side. Programs can differ in whether a distance exactly equal
to *r* counts as a match, in how many templates they compare, and in what they
report when nothing matches, so small differences between programs are to be
expected.

The WFDB Toolbox for MATLAB also contains a function named `msentropy`, with
different arguments. If both are installed, check which one MATLAB finds with
`which -all msentropy`.

## 8. Not included

- Entropy of the components of an empirical mode decomposition or Hilbert-Huang
  transform, used in some of the studies listed in PUBLICATIONS.md. These need
  decomposition code that is distributed separately by its authors.
- Composite and refined-composite multiscale entropy, and other variants of
  the coarse-graining step.
