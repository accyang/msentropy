"""Generate the synthetic test signals in this folder.

The signals are stored as text with 17 significant digits, so MATLAB and
Python read exactly the same double-precision numbers.  The files in the
repository are the reference: this script only documents how they were made
(a different NumPy version could produce different random numbers).

    python make_signals.py            # writes into the folder of this script
"""

import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def pink(n, rng):
    """1/f noise by shaping the spectrum of white noise; zero mean, unit SD."""
    spectrum = np.fft.rfft(rng.standard_normal(n))
    f = np.fft.rfftfreq(n)
    f[0] = f[1]
    x = np.fft.irfft(spectrum / np.sqrt(f), n)
    return (x - x.mean()) / x.std(ddof=1)


def ar1(n, phi, rng, burn=200):
    """First-order autoregressive series."""
    e = rng.standard_normal(n + burn)
    x = np.zeros(n + burn)
    for t in range(1, n + burn):
        x[t] = phi * x[t - 1] + e[t]
    return x[burn:]


def logistic(n, a=3.9, x0=0.4, burn=100):
    """Logistic map x -> a x (1 - x), a deterministic chaotic series."""
    x = np.empty(n + burn)
    x[0] = x0
    for t in range(1, n + burn):
        x[t] = a * x[t - 1] * (1.0 - x[t - 1])
    return x[burn:]


def main():
    rng = np.random.default_rng(20261225)
    signals = {
        # Gaussian white noise: entropy falls with scale.
        "white_2000": rng.standard_normal(2000),
        # 1/f noise: entropy stays roughly constant across scales.
        "pink_2000": pink(2000, rng),
        # Short autocorrelated series, the length of a resting fMRI run.
        "ar1_195": ar1(195, 0.6, rng),
        # Deterministic chaos.
        "logistic_1500": logistic(1500),
    }
    # Integer-valued series shaped like RR intervals in milliseconds: tests
    # data with many repeated values.
    rr = np.rint(850 + 70 * pink(3000, rng) + 20 * rng.standard_normal(3000))
    for name, x in signals.items():
        np.savetxt(os.path.join(HERE, name + ".txt"), x, fmt="%.17g")
    np.savetxt(os.path.join(HERE, "rrlike_3000.txt"), rr, fmt="%d")


if __name__ == "__main__":
    main()
