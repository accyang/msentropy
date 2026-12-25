"""Multiscale entropy (MSE) and sample entropy of time series.

The functions follow Costa, Goldberger and Peng (2002, 2005) and Richman and
Moorman (2000).  They give the same numbers as the MATLAB functions of the
same names in this toolbox.

msentropy toolbox 2.0.0 (2026-12-25)
Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from __future__ import annotations

import math

import numpy as np

from ._version import __version__

__all__ = [
    "msentropy",
    "spen",
    "coarsegraining",
    "complexity_index",
    "sampen",
    "coarsegrain",
]

# Series with at most this many templates are compared in one pairwise matrix.
_DIRECT_MAX = 150
# Target size of one block of the banded comparison (elements).
_BLOCK_ELEMENTS = 1_000_000

_numba_kernel = None
_numba_tried = False


# --------------------------------------------------------------------------
# Counting of matching template pairs
# --------------------------------------------------------------------------
# B is the number of pairs (i < j) of templates of length m that match and A
# the number of pairs of templates of length m + 1 that match, among the
# n - m templates that start at points 0 .. n-m-1 (Richman and Moorman, 2000).
# A template never matches itself.  The counts are exact.
#
# Short series are compared in one pairwise matrix.  For longer series the
# templates are first sorted by their first point: a template can then only
# match templates that lie within r of it in the sorted order, so only that
# band is examined.  Every comparison inside the band is the same
# floating-point comparison as in the direct method, so the counts are
# identical whichever method is used.

def _count_numpy(y, m, r, inclusive):
    """Return (A, B) for a finite, C-contiguous 1-D float64 array ``y``."""
    n = y.shape[0]
    nt = n - m
    if nt < 2:
        return 0, 0
    within = np.less_equal if inclusive else np.less

    if nt <= _DIRECT_MAX:
        d = np.ones((nt, nt), dtype=bool)
        for k in range(m):
            d &= within(np.abs(y[k:nt + k, None] - y[None, k:nt + k]), r)
        # The matrix is symmetric with a true diagonal (self-matches).
        b = (int(np.count_nonzero(d)) - nt) // 2
        d &= within(np.abs(y[m:nt + m, None] - y[None, m:nt + m]), r)
        a = (int(np.count_nonzero(d)) - nt) // 2
        return a, b

    # Sort the templates by the first point that is compared (for m = 0 that
    # is the only point, and every pair of the empty templates counts for B).
    # t[k, i] is point k of the template with the i-th smallest first point.
    order = np.argsort(y[:nt], kind="stable")
    t = np.empty((m + 1, nt))
    for k in range(m + 1):
        t[k] = y[order + k]
    ys = t[0]
    a = 0
    b = nt * (nt - 1) // 2 if m == 0 else 0
    w = nt           # band width seen in the last block
    jmax = 0         # last sorted position inside the band
    i0 = 0
    while i0 < nt:
        blk = max(1, min(_BLOCK_ELEMENTS // max(w, 1), max(128, -(-w // 2))))
        i1 = min(i0 + blk, nt) - 1
        # Advance the band edge: the last template within r of template i1.
        # All templates beyond it differ from every template of this block by
        # r or more in the first point, so they cannot match.
        limit = ys[i1]
        guess = int(np.searchsorted(ys, limit + r, side="right")) - 1
        jmax = max(jmax, i1, min(guess, nt - 1))
        if inclusive:
            while jmax + 1 < nt and ys[jmax + 1] - limit <= r:
                jmax += 1
        else:
            while jmax + 1 < nt and ys[jmax + 1] - limit < r:
                jmax += 1
        # Keep the block within memory when the band is suddenly much wider
        # (many identical values).  A band wider than needed is harmless.
        nb = i1 - i0 + 1
        width = jmax - i0 + 1
        while nb > 1 and nb * width > 4 * _BLOCK_ELEMENTS:
            nb = -(-nb // 2)
            i1 = i0 + nb - 1

        # Rows are the templates of this block, columns those of the band.
        d = np.ones((nb, width), dtype=bool)
        for k in range(m):
            d &= within(np.abs(t[k, i0:i1 + 1, None] - t[k, None, i0:jmax + 1]), r)
        if m > 0:
            # The leading nb-by-nb square compares the block with itself: it
            # is symmetric with a true diagonal, so it holds (count - nb) / 2
            # pairs.  Every later column is a different, later template.
            b += (int(np.count_nonzero(d[:, :nb])) - nb) // 2
            b += int(np.count_nonzero(d[:, nb:]))
        d &= within(np.abs(t[m, i0:i1 + 1, None] - t[m, None, i0:jmax + 1]), r)
        a += (int(np.count_nonzero(d[:, :nb])) - nb) // 2
        a += int(np.count_nonzero(d[:, nb:]))

        w = jmax - i1 + 1
        i0 = i1 + 1
    return a, b


def _get_numba_kernel():
    """Compile the optional Numba kernel on first use; None if unavailable."""
    global _numba_kernel, _numba_tried
    if _numba_tried:
        return _numba_kernel
    _numba_tried = True
    try:
        import numba

        @numba.njit(nogil=True)
        def kernel(y, m, r, inclusive):  # pragma: no cover - compiled
            nt = y.shape[0] - m
            a = 0
            b = 0
            if nt < 2:
                return a, b
            if m == 0:
                b = nt * (nt - 1) // 2
            order = np.argsort(y[:nt])
            ys = y[:nt][order]
            for ii in range(nt - 1):
                i = order[ii]
                first = ys[ii]
                for jj in range(ii + 1, nt):
                    # Sorted order: once the first points are r or more apart
                    # no later template can match this one.
                    gap = ys[jj] - first
                    if inclusive:
                        if gap > r:
                            break
                    else:
                        if gap >= r:
                            break
                    j = order[jj]
                    k = 1
                    if inclusive:
                        while k < m and abs(y[i + k] - y[j + k]) <= r:
                            k += 1
                    else:
                        while k < m and abs(y[i + k] - y[j + k]) < r:
                            k += 1
                    if m == 0:
                        a += 1          # gap is the only point compared
                    elif k == m:
                        b += 1
                        if inclusive:
                            if abs(y[i + m] - y[j + m]) <= r:
                                a += 1
                        else:
                            if abs(y[i + m] - y[j + m]) < r:
                                a += 1
            return a, b

        kernel(np.arange(6.0), 1, 0.5, False)  # compile now, fail here if it cannot
        _numba_kernel = kernel
    except Exception:
        _numba_kernel = None
    return _numba_kernel


def _select_backend(backend):
    if backend == "numpy":
        return _count_numpy, "numpy"
    if backend in ("auto", "numba"):
        kernel = _get_numba_kernel()
        if kernel is not None:
            return kernel, "numba"
        if backend == "numba":
            raise RuntimeError(
                "backend='numba' was requested but Numba could not be imported or "
                "could not compile; install numba or use backend='numpy'"
            )
        return _count_numpy, "numpy"
    raise ValueError("backend must be 'auto', 'numpy' or 'numba'")


# --------------------------------------------------------------------------
# Building blocks
# --------------------------------------------------------------------------
def _coarse(y, tau):
    """Coarse-grain a 1-D float64 array by the integer factor ``tau``.

    The ``tau`` points of each window are added one after another, in order,
    and the total is divided by ``tau``.  Keeping this order makes the result
    identical, bit for bit, to the MATLAB implementation.
    """
    nb = y.shape[0] // tau
    out = np.zeros(nb)
    if nb == 0:
        return out
    end = nb * tau
    for j in range(tau):
        out += y[j:end:tau]
    out /= tau
    return out


def _mse_one(x, m, r, scales, normalize, inclusive, count):
    """Multiscale entropy of one finite-length 1-D float64 series."""
    n_scales = len(scales)
    e = np.full(n_scales, np.nan)
    a_all = np.zeros(n_scales, dtype=np.int64)
    b_all = np.zeros(n_scales, dtype=np.int64)
    if x.shape[0] < 2 or not np.all(np.isfinite(x)):
        return e, a_all, b_all, np.nan, np.nan
    mu = x.mean()
    sd = x.std(ddof=1)
    if normalize:
        y = x - mu
        with np.errstate(divide="ignore", invalid="ignore"):
            y = y / y.std(ddof=1)
        if not np.all(np.isfinite(y)):
            return e, a_all, b_all, float(mu), float(sd)  # constant series
    else:
        y = x
    for s, tau in enumerate(scales):
        c = _coarse(y, int(tau))
        a, b = count(c, m, r, inclusive)
        a_all[s] = a
        b_all[s] = b
        if b > 0:
            e[s] = -math.log(a / b) if a > 0 else math.inf
    return e, a_all, b_all, float(mu), float(sd)


def _as_series(x, axis):
    """Return (series, other_shape): series is (K, T) float64, C-contiguous."""
    a = np.asarray(x)
    if a.dtype.kind not in "fiub":
        raise TypeError("x must be a real numeric array")
    if a.ndim == 0 or a.size == 0:
        raise ValueError("x is empty")
    a = np.moveaxis(a.astype(np.float64, copy=False), axis, 0)
    other_shape = a.shape[1:]
    series = np.ascontiguousarray(a.reshape(a.shape[0], -1).T)
    return series, other_shape


def _check_m_r(m, r):
    if isinstance(m, bool) or not isinstance(m, (int, np.integer)) or m < 0:
        raise ValueError("m must be an integer greater than or equal to 0")
    if isinstance(r, bool) or not isinstance(r, (int, float, np.integer, np.floating)):
        raise TypeError("r must be a positive number")
    if not math.isfinite(r) or r <= 0:
        raise ValueError("r must be a positive number")
    return int(m), float(r)


def _check_scales(scales):
    if isinstance(scales, bool):
        raise ValueError("scales must be a positive integer or a sequence of positive integers")
    if isinstance(scales, (int, np.integer)):
        if scales < 1:
            raise ValueError("scales must be at least 1")
        return np.arange(1, int(scales) + 1, dtype=np.int64)
    s = np.asarray(scales)
    if (s.ndim != 1 or s.size == 0 or s.dtype.kind not in "iuf"
            or not np.all(np.isfinite(s)) or np.any(s < 1) or np.any(s != np.floor(s))):
        raise ValueError("scales must be a positive integer or a sequence of positive integers")
    return s.astype(np.int64)


# --------------------------------------------------------------------------
# Public functions
# --------------------------------------------------------------------------
def msentropy(x, m=2, r=0.15, scales=20, *, normalize=True, inclusive=False,
              axis=0, backend="auto", return_info=False):
    """Multiscale entropy (MSE) of one or more time series.

    The calculation follows Costa, Goldberger and Peng (2002, 2005):

    1. ``x`` is normalised to zero mean and unit standard deviation.
    2. For each scale factor ``tau`` the series is coarse-grained by averaging
       consecutive, non-overlapping windows of ``tau`` points.
    3. Sample entropy ``SampEn(m, r)`` is computed on each coarse-grained
       series.  The tolerance is not rescaled: ``r`` stays a fraction of the
       standard deviation of the *original* series at every scale.

    Parameters
    ----------
    x : array_like
        One series (1-D), or several series in an N-D array with time along
        ``axis``.
    m : int, default 2
        Template (pattern) length, 0 or larger.
    r : float, default 0.15
        Tolerance as a fraction of the standard deviation of ``x``; ``r > 0``.
    scales : int or sequence of int, default 20
        An integer ``S`` computes scale factors ``1 .. S``.  A sequence lists
        the scale factors to compute.
    normalize : bool, default True
        With ``False`` the series is used as given and ``r`` is an absolute
        tolerance in signal units.
    inclusive : bool, default False
        With ``False`` two templates match when their distance is less than
        ``r``, as in every earlier release of this toolbox.  With ``True``
        they match when the distance is less than or equal to ``r``, the rule
        of some other programs.  The two differ only when a distance equals
        ``r`` exactly.
    axis : int, default 0
        Axis of ``x`` that holds time.
    backend : {"auto", "numpy", "numba"}, default "auto"
        ``"auto"`` uses Numba when it is installed (much faster for long
        series; the first call compiles for a second or two) and NumPy
        otherwise.  Both give the same counts.
    return_info : bool, default False
        Also return a dictionary of details (see Returns).

    Returns
    -------
    e : ndarray
        Entropy for each scale: shape ``(n_scales,)`` for a 1-D ``x``, or
        ``(n_scales, ...)`` followed by the remaining dimensions of ``x``.
        ``inf`` means no pair of templates of length ``m + 1`` matched.
        ``nan`` means no pair of templates of length ``m`` matched, the series
        is constant or contains NaN or infinity, or the coarse-grained series
        has fewer than ``m + 2`` points.
    info : dict
        Only when ``return_info`` is true.  Keys: ``scales``, ``npoints``
        (points in each coarse-grained series), ``A`` and ``B`` (matching
        template pairs of length ``m + 1`` and ``m``; same shape as ``e``),
        ``m``, ``r``, ``normalize``, ``inclusive``, ``mean``, ``sd`` (of each
        input series), ``backend`` and ``version``.

    Examples
    --------
    >>> import numpy as np
    >>> from msentropy import msentropy
    >>> x = np.random.default_rng(0).standard_normal(5000)
    >>> e = msentropy(x, 2, 0.15, 20)          # EEG / heart-rate convention
    >>> e.shape
    (20,)
    >>> # short resting-state fMRI series: msentropy(bold, 1, 0.35, 5)
    """
    m, r = _check_m_r(m, r)
    scale_list = _check_scales(scales)
    series, other_shape = _as_series(x, axis)
    count, used = _select_backend(backend)

    n_series, n_time = series.shape
    n_scales = scale_list.shape[0]
    e = np.empty((n_scales, n_series))
    a_all = np.empty((n_scales, n_series), dtype=np.int64)
    b_all = np.empty((n_scales, n_series), dtype=np.int64)
    mean = np.empty(n_series)
    sd = np.empty(n_series)
    for k in range(n_series):
        e[:, k], a_all[:, k], b_all[:, k], mean[k], sd[k] = _mse_one(
            series[k], m, r, scale_list, bool(normalize), bool(inclusive), count)

    out_shape = (n_scales,) + other_shape
    e = e.reshape(out_shape)
    if not return_info:
        return e
    info = {
        "scales": scale_list,
        "npoints": n_time // scale_list,
        "A": a_all.reshape(out_shape),
        "B": b_all.reshape(out_shape),
        "m": m,
        "r": r,
        "normalize": bool(normalize),
        "inclusive": bool(inclusive),
        "mean": mean.reshape(other_shape),
        "sd": sd.reshape(other_shape),
        "backend": used,
        "version": __version__,
    }
    return e, info


def spen(x, m=2, r=0.15, *, normalize=True, inclusive=False, axis=0,
         backend="auto", return_counts=False):
    """Sample entropy (SampEn) of one or more time series.

    ``x`` is normalised to zero mean and unit standard deviation and
    ``SampEn(m, r) = -log(A / B)`` of Richman and Moorman (2000) is returned,
    where ``B`` is the number of pairs of templates of length ``m`` that match
    within the tolerance ``r`` and ``A`` the number of pairs of templates of
    length ``m + 1`` that match.  A template never matches itself.  The result
    equals the first value of ``msentropy(x, m, r, 1)``.

    Parameters
    ----------
    x, m, r, normalize, inclusive, axis, backend
        As for :func:`msentropy`.
    return_counts : bool, default False
        Also return the counts ``A`` and ``B``.

    Returns
    -------
    e : float or ndarray
        A float for a 1-D ``x``; otherwise an array with the remaining
        dimensions of ``x``.  ``inf`` and ``nan`` as for :func:`msentropy`.
    A, B : int or ndarray
        Only when ``return_counts`` is true.

    Examples
    --------
    >>> import numpy as np
    >>> from msentropy import spen
    >>> x = np.random.default_rng(0).standard_normal(1000)
    >>> e = spen(x, 2, 0.15)
    """
    e, info = msentropy(x, m, r, [1], normalize=normalize, inclusive=inclusive,
                        axis=axis, backend=backend, return_info=True)
    e, a, b = e[0], info["A"][0], info["B"][0]
    if np.ndim(e) == 0:
        e, a, b = float(e), int(a), int(b)
    if return_counts:
        return e, a, b
    return e


def coarsegraining(x, tau, axis=0):
    """Coarse-grain a time series for multiscale analysis.

    Consecutive, non-overlapping windows of ``tau`` points are averaged:
    ``y[j] = mean(x[j*tau : (j+1)*tau])`` for ``j = 0 .. n // tau - 1``.
    Points left over at the end (fewer than ``tau``) are dropped.

    Parameters
    ----------
    x : array_like
        One series (1-D), or several series with time along ``axis``.
    tau : int
        Scale factor, 1 or larger.  ``tau = 1`` returns a copy of ``x``.
    axis : int, default 0
        Axis of ``x`` that holds time.

    Returns
    -------
    y : ndarray
        The coarse-grained series, with ``n // tau`` points along ``axis``.

    Examples
    --------
    >>> from msentropy import coarsegraining
    >>> coarsegraining([1, 2, 3, 4, 5, 6, 7, 8, 9, 10], 3)
    array([2., 5., 8.])
    """
    if isinstance(tau, bool) or not isinstance(tau, (int, np.integer)) or tau < 1:
        raise ValueError("tau must be a positive integer")
    series, other_shape = _as_series(x, axis)
    out = np.stack([_coarse(s, int(tau)) for s in series], axis=1)
    out = out.reshape((out.shape[0],) + other_shape)
    return np.moveaxis(out, 0, axis)


def complexity_index(e, scales=None, method="mean"):
    """Summarise a multiscale entropy curve over scales.

    Parameters
    ----------
    e : array_like
        Output of :func:`msentropy`: one curve (1-D), or curves along the
        first axis.
    scales : sequence of int, optional
        Scale factors to include, assuming ``e`` was computed for scale
        factors ``1 .. S`` so that row ``i - 1`` holds scale ``i``.  All
        scales by default.
    method : {"mean", "sum"}, default "mean"
        ``"mean"`` averages the finite values and leaves out ``inf`` and
        ``nan``; the result is ``nan`` when no value is finite.  ``"sum"``
        adds the values and is ``nan`` when any selected value is ``inf`` or
        ``nan``, because leaving values out would bias a sum.

    Returns
    -------
    ci : float or ndarray
        A float for a 1-D ``e``; otherwise an array with the remaining
        dimensions of ``e``.

    Examples
    --------
    >>> import numpy as np
    >>> from msentropy import msentropy, complexity_index
    >>> x = np.random.default_rng(0).standard_normal(5000)
    >>> e = msentropy(x, 2, 0.15, 20)
    >>> short = complexity_index(e, range(1, 6))     # mean over scales 1-5
    >>> long = complexity_index(e, range(6, 21))     # mean over scales 6-20
    """
    v = np.asarray(e, dtype=np.float64)
    if v.ndim == 0 or v.size == 0:
        raise ValueError("e is empty")
    if scales is not None:
        idx = np.asarray(list(scales))
        if (idx.ndim != 1 or idx.size == 0 or idx.dtype.kind not in "iu"
                or np.any(idx < 1) or np.any(idx > v.shape[0])):
            raise ValueError(f"scales must be scale factors between 1 and {v.shape[0]}")
        v = v[idx - 1]
    ok = np.isfinite(v)
    if method == "mean":
        n = ok.sum(axis=0)
        total = np.where(ok, v, 0.0).sum(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            ci = np.where(n > 0, total / n, np.nan)
    elif method == "sum":
        with np.errstate(invalid="ignore"):
            ci = np.where(ok.all(axis=0), np.where(ok, v, 0.0).sum(axis=0), np.nan)
    else:
        raise ValueError("method must be 'mean' or 'sum'")
    return float(ci) if np.ndim(ci) == 0 else ci


# Aliases with the more common spellings.
sampen = spen
coarsegrain = coarsegraining
