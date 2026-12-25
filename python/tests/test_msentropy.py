"""Self-test of the msentropy package (Python).

Run from the ``python`` folder with either

    python -m unittest discover -s tests -v
    python -m pytest tests

The reference values in ``testdata/reference.json`` were computed with the
earlier, unversioned MATLAB release of the toolbox, so passing these tests
means this release reproduces its numbers.
"""

import json
import math
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import msentropy as ms
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    import msentropy as ms

from msentropy import _core

TESTDATA = os.path.join(HERE, "..", "..", "testdata")


def load_signal(name):
    return np.loadtxt(os.path.join(TESTDATA, name))


def brute_count(y, m, r, inclusive):
    """Direct transcription of the definition, one pair of templates at a time."""
    n = len(y)
    nt = n - m
    a = b = 0
    for i in range(nt - 1):
        for j in range(i + 1, nt):
            match = True
            for k in range(m):
                d = abs(y[i + k] - y[j + k])
                if (d > r) if inclusive else (d >= r):
                    match = False
                    break
            if match:
                b += 1
                d = abs(y[i + m] - y[j + m])
                if (d <= r) if inclusive else (d < r):
                    a += 1
    return a, b


def available_backends():
    backends = ["numpy"]
    if _core._get_numba_kernel() is not None:
        backends.append("numba")
    return backends


class ReferenceValues(unittest.TestCase):
    """Numbers of the earlier MATLAB release."""

    def test_reference_cases(self):
        with open(os.path.join(TESTDATA, "reference.json"), encoding="utf-8") as f:
            ref = json.load(f)
        self.assertGreaterEqual(len(ref["cases"]), 10)
        for backend in available_backends():
            for case in ref["cases"]:
                with self.subTest(case=case["id"], backend=backend):
                    x = load_signal(case["signal"])
                    want = np.array([float(v) for v in case["expected"]])
                    got = ms.msentropy(x, case["m"], case["r"], case["scales"], backend=backend)
                    self.assertEqual(got.shape, (case["scales"],))
                    np.testing.assert_array_equal(np.isnan(got), np.isnan(want))
                    np.testing.assert_array_equal(np.isinf(got), np.isinf(want))
                    fin = np.isfinite(want)
                    np.testing.assert_allclose(got[fin], want[fin], rtol=0, atol=1e-10)


class Definition(unittest.TestCase):
    def setUp(self):
        self.white = load_signal("white_2000.txt")
        self.rr = load_signal("rrlike_3000.txt")

    def test_counts_equal_the_definition(self):
        segments = [self.white[:60], self.white[100:230], self.rr[:90], self.rr[499:560], self.white[:7]]
        for backend in available_backends():
            for y in segments:
                for m in range(4):
                    for inclusive in (False, True):
                        # raw units: integer data give many exact ties with r = 20
                        for r in (0.2, 0.5, 20):
                            with self.subTest(backend=backend, n=len(y), m=m, r=r, inclusive=inclusive):
                                _, a, b = ms.spen(y, m, r, normalize=False, inclusive=inclusive,
                                                  backend=backend, return_counts=True)
                                self.assertEqual((a, b), brute_count(y, m, r, inclusive))

    def test_banded_method_equals_the_definition(self):
        # Long series use a sorted, banded comparison.  Force it on short
        # series as well, with small blocks, and compare with the definition.
        segments = [self.white[:150], self.rr[:200], self.rr[1000:1040], self.white[:9]]
        saved = (_core._DIRECT_MAX, _core._BLOCK_ELEMENTS)
        try:
            for direct_max, block in ((0, 1_000_000), (0, 300), (0, 1)):
                _core._DIRECT_MAX, _core._BLOCK_ELEMENTS = direct_max, block
                for y in segments:
                    for m in range(4):
                        for inclusive in (False, True):
                            for r in (0.2, 20, 500):
                                with self.subTest(block=block, n=len(y), m=m, r=r, inclusive=inclusive):
                                    _, a, b = ms.spen(y, m, r, normalize=False, inclusive=inclusive,
                                                      backend="numpy", return_counts=True)
                                    self.assertEqual((a, b), brute_count(y, m, r, inclusive))
        finally:
            _core._DIRECT_MAX, _core._BLOCK_ELEMENTS = saved

    def test_direct_and_banded_methods_agree(self):
        results = []
        saved = (_core._DIRECT_MAX, _core._BLOCK_ELEMENTS)
        try:
            for direct_max, block in ((10**9, 1_000_000), (0, 1_000_000), (0, 5000)):
                _core._DIRECT_MAX, _core._BLOCK_ELEMENTS = direct_max, block
                results.append(ms.msentropy(self.rr, 2, 0.15, 10, backend="numpy", return_info=True))
        finally:
            _core._DIRECT_MAX, _core._BLOCK_ELEMENTS = saved
        for e, info in results[1:]:
            np.testing.assert_array_equal(info["A"], results[0][1]["A"])
            np.testing.assert_array_equal(info["B"], results[0][1]["B"])
            np.testing.assert_array_equal(e, results[0][0])

    def test_backends_agree(self):
        if "numba" not in available_backends():
            self.skipTest("Numba is not installed")
        for x, m, r in ((self.white, 2, 0.15), (self.rr, 2, 0.15), (self.white[:195], 1, 0.35)):
            e1, i1 = ms.msentropy(x, m, r, 10, backend="numpy", return_info=True)
            e2, i2 = ms.msentropy(x, m, r, 10, backend="numba", return_info=True)
            np.testing.assert_array_equal(i1["A"], i2["A"])
            np.testing.assert_array_equal(i1["B"], i2["B"])
            np.testing.assert_array_equal(e1, e2)
            self.assertEqual((i1["backend"], i2["backend"]), ("numpy", "numba"))

    def test_white_noise_against_analytic_value(self):
        # For Gaussian white noise the expected SampEn at scale tau is
        # -log(erf(r*sqrt(tau)/2)): two independent coarse-grained values differ
        # by a normal variable of variance 2/tau (see docs/METHODS.md).  2000
        # points give a rough estimate.
        e = ms.msentropy(self.white, 2, 0.15, 3)
        theory = np.array([-math.log(math.erf(0.15 * math.sqrt(t) / 2)) for t in (1, 2, 3)])
        self.assertTrue(np.all(np.abs(e - theory) / theory < 0.05))


class CoarseGraining(unittest.TestCase):
    def test_coarsegraining(self):
        white = load_signal("white_2000.txt")
        np.testing.assert_array_equal(ms.coarsegraining(np.arange(1, 11), 3), [2.0, 5.0, 8.0])
        np.testing.assert_array_equal(ms.coarsegraining(white, 1), white)
        c7 = ms.coarsegraining(white, 7)
        self.assertEqual(c7.shape, (285,))
        np.testing.assert_allclose(c7, white[:285 * 7].reshape(285, 7).mean(axis=1), rtol=0, atol=1e-14)
        self.assertEqual(ms.coarsegraining(white[:5], 9).shape, (0,))
        two = np.stack([white, white[::-1]], axis=1)
        c = ms.coarsegraining(two, 4)
        self.assertEqual(c.shape, (500, 2))
        np.testing.assert_array_equal(c[:, 1], ms.coarsegraining(white[::-1], 4))
        np.testing.assert_array_equal(ms.coarsegraining(two.T, 4, axis=1), c.T)
        self.assertIs(ms.coarsegrain, ms.coarsegraining)


class Consistency(unittest.TestCase):
    def setUp(self):
        self.white = load_signal("white_2000.txt")
        self.rr = load_signal("rrlike_3000.txt")

    def test_functions_shapes_and_options(self):
        white, rr = self.white, self.rr
        e, info = ms.msentropy(white, 2, 0.15, 20, return_info=True)
        e1, a1, b1 = ms.spen(white, 2, 0.15, return_counts=True)
        self.assertIsInstance(e1, float)
        self.assertEqual((e1, a1, b1), (e[0], info["A"][0], info["B"][0]))
        self.assertIs(ms.sampen, ms.spen)
        np.testing.assert_array_equal(ms.msentropy(white, 2, 0.15, [1, 5, 20]), e[[0, 4, 19]])
        np.testing.assert_array_equal(ms.msentropy(white), e)                       # defaults
        np.testing.assert_array_equal(ms.msentropy(list(white), 2, 0.15, 20), e)     # a list
        np.testing.assert_array_equal(ms.msentropy(rr.astype(np.float32), 2, 0.15, 5),
                                      ms.msentropy(rr, 2, 0.15, 5))
        np.testing.assert_array_equal(ms.msentropy(rr.astype(int), 2, 0.15, 5),
                                      ms.msentropy(rr, 2, 0.15, 5))
        np.testing.assert_array_equal(info["scales"], np.arange(1, 21))
        np.testing.assert_array_equal(info["npoints"], 2000 // np.arange(1, 21))
        np.testing.assert_array_equal(-np.log(info["A"] / info["B"]), e)
        self.assertEqual((info["m"], info["r"], info["version"]), (2, 0.15, ms.__version__))

        cols = np.stack([white, rr[:2000], white[::-1]], axis=1)                    # time x series
        em, infom = ms.msentropy(cols, 1, 0.35, 5, return_info=True)
        self.assertEqual(em.shape, (5, 3))
        self.assertEqual(infom["A"].shape, (5, 3))
        for k in range(3):
            np.testing.assert_array_equal(em[:, k], ms.msentropy(cols[:, k], 1, 0.35, 5))
        np.testing.assert_array_equal(ms.msentropy(cols.T, 1, 0.35, 5, axis=1), em)  # series x time
        np.testing.assert_array_equal(ms.spen(cols, 1, 0.35), em[0])
        vol = np.stack([cols, cols[::-1]], axis=2)                                  # time x 3 x 2
        self.assertEqual(ms.msentropy(vol, 1, 0.35, 5).shape, (5, 3, 2))
        self.assertEqual(ms.msentropy(np.moveaxis(vol, 0, -1), 1, 0.35, 5, axis=-1).shape, (5, 3, 2))

        # Normalising by hand gives the same entropy as the default.
        y = white - white.mean()
        z = y / y.std(ddof=1)
        np.testing.assert_array_equal(ms.msentropy(z, 2, 0.15, 10, normalize=False), e[:10])
        # A tolerance in raw units equals the same tolerance in SD units.
        e_raw = ms.msentropy(white, 2, 0.15 * white.std(ddof=1), 10, normalize=False)
        np.testing.assert_allclose(e_raw, e[:10], rtol=0, atol=1e-9)

    def test_strict_and_inclusive_tolerance(self):
        _, a_s, b_s = ms.spen(self.rr, 2, 20, normalize=False, return_counts=True)
        _, a_i, b_i = ms.spen(self.rr, 2, 20, normalize=False, inclusive=True, return_counts=True)
        self.assertGreater(b_i, b_s)
        self.assertGreater(a_i, a_s)
        self.assertEqual(ms.spen(self.white, 2, 0.15, inclusive=True), ms.spen(self.white, 2, 0.15))

    def test_values_that_cannot_be_estimated(self):
        white = self.white
        self.assertTrue(np.all(np.isnan(ms.msentropy(np.ones(50), 2, 0.15, 3))))        # constant
        x = white[:100].copy()
        x[39] = np.nan
        self.assertTrue(np.all(np.isnan(ms.msentropy(x, 2, 0.15, 3))))                  # missing value
        x[39] = np.inf
        self.assertTrue(np.all(np.isnan(ms.msentropy(x, 2, 0.15, 3))))
        self.assertTrue(np.all(np.isnan(ms.msentropy(white[:3], 2, 0.15, 2))))          # too short
        self.assertTrue(math.isnan(ms.msentropy(white[:30], 2, 0.15, [1, 40])[1]))      # scale > length
        e, a, b = ms.spen([1, 1.01, 3, 5, 7, 9, 11], 1, 0.1, normalize=False, return_counts=True)
        self.assertEqual((a, b), (0, 1))
        self.assertEqual(e, math.inf)                                                   # A = 0
        e, a, b = ms.spen([1, 3, 5, 7, 9, 11], 1, 0.1, normalize=False, return_counts=True)
        self.assertEqual((a, b), (0, 0))
        self.assertTrue(math.isnan(e))                                                  # B = 0
        self.assertEqual(ms.spen(np.full(40, 5.0), 2, 0.5, normalize=False), 0.0)       # constant, raw units

    def test_complexity_index(self):
        v = [1, 2, math.inf, 4, math.nan]
        self.assertEqual(ms.complexity_index(v), 7 / 3)
        self.assertEqual(ms.complexity_index(v, [1, 2]), 1.5)
        self.assertTrue(math.isnan(ms.complexity_index(v, method="sum")))
        self.assertEqual(ms.complexity_index(v, [1, 2, 4], "sum"), 7.0)
        self.assertTrue(math.isnan(ms.complexity_index([math.nan, math.inf])))
        np.testing.assert_array_equal(ms.complexity_index([[1, 10], [3, math.inf], [5, 30]]), [3.0, 20.0])
        e = ms.msentropy(self.white, 2, 0.15, 20)
        self.assertAlmostEqual(ms.complexity_index(e), e.mean(), places=12)
        self.assertAlmostEqual(ms.complexity_index(e, range(1, 6)), e[:5].mean(), places=12)
        self.assertAlmostEqual(ms.complexity_index(e, method="sum"), e.sum(), places=9)

    def test_invalid_input_is_rejected(self):
        white = self.white
        e = ms.msentropy(white, 2, 0.15, 20)
        bad_calls = [
            lambda: ms.msentropy([], 2, 0.15, 5),
            lambda: ms.msentropy(white, 1.5, 0.15, 5),
            lambda: ms.msentropy(white, -1, 0.15, 5),
            lambda: ms.msentropy(white, 2, 0, 5),
            lambda: ms.msentropy(white, 2, -0.1, 5),
            lambda: ms.msentropy(white, 2, math.inf, 5),
            lambda: ms.msentropy(white, 2, 0.15, 0),
            lambda: ms.msentropy(white, 2, 0.15, [1, 2.5]),
            lambda: ms.msentropy(white, 2, 0.15, []),
            lambda: ms.msentropy(white, 2, 0.15, 5, backend="fortran"),
            lambda: ms.msentropy(np.array(["a", "b"]), 2, 0.15, 5),
            lambda: ms.msentropy(white + 1j, 2, 0.15, 5),
            lambda: ms.coarsegraining(white, 0),
            lambda: ms.coarsegraining(white, 2.5),
            lambda: ms.complexity_index(e, [25]),
            lambda: ms.complexity_index(e, method="median"),
        ]
        for i, call in enumerate(bad_calls):
            with self.subTest(call=i):
                with self.assertRaises((ValueError, TypeError)):
                    call()


if __name__ == "__main__":
    unittest.main(verbosity=2)
