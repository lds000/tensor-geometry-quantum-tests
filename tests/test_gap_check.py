"""Check massive and massless radial integrals against independent Fourier packets."""

import math
import unittest

import numpy as np

from src.gap_check import endpoint, spectral


class GapTest(unittest.TestCase):
    def test_fourier_displacement(self):
        for mu in (0, 1):
            with self.subTest(mu=mu):
                predicted = spectral(1.25, mu)
                for n in (32, 48):
                    measured, drift, edge = endpoint(1.25, mu, n)
                    self.assertAlmostEqual(measured, predicted, delta=1e-11)
                    self.assertLess(drift, 1e-13)
                    self.assertLess(edge, 1e-14)

    def test_gaussian_massless_curve(self):
        times = np.array([0, 0.25, 1.25, 2.5, np.inf])
        expected = (1 + 2 * np.exp(-(times**2))) / 3
        np.testing.assert_allclose(spectral(times, 0), expected, atol=1e-12, rtol=0)

    def test_massive_limits(self):
        # Integrate k^4/(k^2+1) = k^2 - 1 + 1/(k^2+1) against the Gaussian.
        limit = (2 * math.sqrt(math.pi) * math.e * math.erfc(1) - 1) / 3
        start, middle, end = spectral([0, 1.25, np.inf], 1)
        self.assertAlmostEqual(start, 1, delta=1e-12)
        self.assertAlmostEqual(end, limit, delta=1e-12)
        self.assertLess(middle, end)
