"""Multiscale entropy of white noise and of 1/f noise.

White noise is irregular at the finest scale only: averaging removes its
structure, so its entropy falls as the scale factor grows.  1/f noise has
structure at every time scale, so its entropy stays roughly level.  The script
prints both curves next to the value expected for white noise.

    python demo_noise.py            # table only
    python demo_noise.py --plot     # also draw the curves (needs matplotlib)

msentropy toolbox 2.0.0 (2026-12-25).  Licence: see the LICENSE file.
"""

import math
import os
import sys

import numpy as np

try:
    from msentropy import complexity_index, msentropy
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from msentropy import complexity_index, msentropy


def main(plot=False):
    rng = np.random.default_rng(1)
    n = 20000
    white = rng.standard_normal(n)

    # 1/f noise: divide the spectrum of white noise by the square root of the
    # frequency.
    spectrum = np.fft.rfft(rng.standard_normal(n))
    f = np.fft.rfftfreq(n)
    f[0] = f[1]
    pink = np.fft.irfft(spectrum / np.sqrt(f), n)

    m, r, n_scales = 2, 0.15, 20
    e_white = msentropy(white, m, r, n_scales)
    e_pink = msentropy(pink, m, r, n_scales)

    # Two independent coarse-grained values of unit-variance white noise
    # differ by a normal variable of variance 2/tau, so the chance that they
    # lie within r of each other is erf(r*sqrt(tau)/2).
    scales = np.arange(1, n_scales + 1)
    expected = np.array([-math.log(math.erf(r * math.sqrt(t) / 2)) for t in scales])

    print("scale   white noise   expected   1/f noise")
    for t, a, b, c in zip(scales, e_white, expected, e_pink):
        print(f"{t:4d} {a:12.3f} {b:11.3f} {c:11.3f}")
    print(f"mean over scales 1-{n_scales}: white {complexity_index(e_white):.3f}, "
          f"1/f {complexity_index(e_pink):.3f}")

    if plot:
        import matplotlib.pyplot as plt

        plt.plot(scales, e_white, "o-", label="White noise")
        plt.plot(scales, expected, "k--", label="White noise, expected")
        plt.plot(scales, e_pink, "s-", label="1/f noise")
        plt.xlabel("Scale factor")
        plt.ylabel(f"Sample entropy (m = {m}, r = {r})")
        plt.title("Multiscale entropy of simulated noise")
        plt.legend()
        plt.show()


if __name__ == "__main__":
    main(plot="--plot" in sys.argv[1:])
