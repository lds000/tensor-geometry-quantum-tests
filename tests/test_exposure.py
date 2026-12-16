"""Endpoint checks use the same scalar packet for every spin input."""

import unittest

import numpy as np

from src.exposure import RADIUS, measure


class ExposureTest(unittest.TestCase):
    def test_compact_onset_and_grid_refinement(self):
        coarse, _, _ = measure(RADIUS, n=64)
        fine, drift, tail = measure(RADIUS, n=80)
        self.assertLess(drift, 1e-13)
        self.assertLess(tail, 1e-10)
        self.assertLess(abs(fine.mean() - 1 / 3), 1e-10)
        self.assertLess(abs(fine.mean() - 1 / 3), abs(coarse.mean() - 1 / 3))
        np.testing.assert_allclose(coarse, fine, rtol=0, atol=1e-8)
        self.assertGreater(np.ptp(fine.reshape(3, 2).mean(axis=1)), 0.2)

    def test_finite_window(self):
        early, _, _ = measure(0.45)
        late, drift, tail = measure(2.75)
        self.assertGreater(early.mean(), 0.5)
        self.assertAlmostEqual(late.mean(), 1 / 3, delta=1e-9)
        self.assertLess(drift, 1e-13)
        self.assertLess(tail, 1e-9)

    def test_anisotropic_rescaling(self):
        vz = 0.8
        signed, drift, tail = measure(RADIUS / vz, z_speed=vz)
        self.assertGreater(abs(signed.mean() - 1 / 3), 0.02)
        scaled = signed / [1, 1, 1, 1, vz, vz]
        self.assertAlmostEqual(scaled.mean(), 1 / 3, delta=1e-9)
        self.assertLess(drift, 1e-13)
        self.assertLess(tail, 1e-9)

    def test_off_axis_freezing_and_decay(self):
        for vz in (1, 0.8):
            start = RADIUS / vz
            first = measure(start, z_speed=vz, full=True)[0]
            second = measure(start + 0.15, z_speed=vz, full=True)[0]
            inv = np.diag([1.0, 1.0, 1 / vz])
            C, D = inv @ first, inv @ second
            self.assertGreater(abs(C[1, 2] + C[2, 1]), 0.05)
            self.assertGreater(abs(C[0, 1] - C[1, 0]), 0.05)
            np.testing.assert_allclose(C + C.T, D + D.T, rtol=0, atol=1e-8)
            np.testing.assert_allclose(
                start * (C - C.T), (start + 0.15) * (D - D.T), rtol=0, atol=1e-8
            )

    def test_radial_gaussian(self):
        for t in (0.5, 1.25, 2.0):
            with self.subTest(time=t):
                signed, drift, tail = measure(t, n=48, gaussian=True)
                expected = (1 + 2 * np.exp(-t * t)) / 3
                np.testing.assert_allclose(signed, expected, rtol=0, atol=1e-11)
                self.assertLess(drift, 1e-13)
                self.assertLess(tail, 1e-12)
