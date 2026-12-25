"""msentropy: multiscale entropy (MSE) and sample entropy of time series.

>>> from msentropy import msentropy
>>> e = msentropy(x, m=2, r=0.15, scales=20)

Functions
---------
msentropy         multiscale entropy curve
spen              sample entropy (alias: sampen)
coarsegraining    coarse-grain a series (alias: coarsegrain)
complexity_index  mean or sum of an MSE curve over scales

The MATLAB functions of the same names give the same numbers.
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from ._core import (
    coarsegrain,
    coarsegraining,
    complexity_index,
    msentropy,
    sampen,
    spen,
)
from ._version import __version__

__all__ = [
    "msentropy",
    "spen",
    "coarsegraining",
    "complexity_index",
    "sampen",
    "coarsegrain",
    "__version__",
]
