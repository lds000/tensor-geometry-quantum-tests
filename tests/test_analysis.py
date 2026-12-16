"""Executable checks of the manuscript's formulas and published-count transcription."""

import json
import math
from pathlib import Path
import unittest

from src import analysis as m
from src.crosscheck import angular_correlation


class ModelTest(unittest.TestCase):
    def test_boundary_and_symmetry(self):
        for c in [-1, 0, 1]:
            self.assertEqual(m.response(c), c)
        for c in [0.01, 0.2, 0.5, 0.7, 0.99]:
            self.assertAlmostEqual(m.response(-c), -m.response(c), places=12)
            self.assertLess(c, m.response(c))
            self.assertLess(m.response(c), 1)
        for c in [1.1, -2.0, float("nan")]:
            with self.assertRaises(ValueError):
                m.response(c)

    def test_independent_spherical_calculation(self):
        for c in [-0.99, -0.2, 0.01, 0.5, m.C, 0.88]:
            self.assertAlmostEqual(
                m.response(c), angular_correlation(c, 192), places=10
            )

    def test_slope_maximum(self):
        self.assertAlmostEqual(
            m.slope(0), 4 / math.pi * math.atan(math.sqrt(2)), places=13
        )
        slopes = [m.slope(i / 100) for i in range(100)]
        self.assertTrue(all(a > b for a, b in zip(slopes, slopes[1:])))
        peak = m.results()["tetrahedral_hypothesis"]["peak_c"]
        self.assertAlmostEqual(m.slope(peak), 1.0, places=10)
        self.assertGreater(m.split_change(peak), m.split_change(m.C))

    def test_product_vs_bell(self):
        s = 4 * angular_correlation(m.C, 192)
        self.assertAlmostEqual(s, 3.15685169709213, places=10)
        self.assertAlmostEqual(s - 2 * math.sqrt(2), 8 * m.split_change(m.C), places=10)
        self.assertAlmostEqual(
            0.75 + m.split_change(0.5), 0.7916160507356295, places=12
        )

    def test_six_angle_null(self):
        # Arbitrary first harmonic, phase offset and constant background.
        for phase in [0.1, 1.0, 2.0, 3.0]:
            sequence = [
                0.17 + 0.78 * math.cos(j * math.pi / 3 + phase) for j in range(6)
            ]
            self.assertAlmostEqual(m.witness(sequence), 0.0, places=14)
        self.assertAlmostEqual(m.witness(m.scan(6, 0)), 0.0, places=14)
        for strength, visibility in [(1, 1), (0.35, 0.9), (0.02, 0.8)]:
            w = m.witness(m.scan(6, strength, visibility, offset=0.012))
            self.assertAlmostEqual(
                w, strength * visibility * (1 - 2 * m.response(0.5)) / 3, places=13
            )

    def test_ten_angle_discriminator(self):
        cubic = [math.cos(j * math.pi / 5) ** 3 for j in range(10)]
        self.assertAlmostEqual(m.witness(cubic), 0.0, places=14)
        for lam, v in [(1.0, 1.0), (0.02, 0.8)]:
            w6 = m.witness(m.scan(6, lam, v))
            w10 = m.witness(m.scan(10, lam, v))
            self.assertAlmostEqual(w10 / w6, 0.0505372196115062, places=11)
        for n in [0, 2, 5]:
            with self.assertRaises(ValueError):
                m.scan(n)

    def test_meraner(self):
        r = m.reconstruct()
        self.assertEqual(r["events"], 24602439)
        self.assertAlmostEqual(2 * math.sqrt(2) - r["S"], 0.00565, delta=0.000005)
        self.assertAlmostEqual(r["sigma_counting"], 0.00057, delta=0.000005)

    def test_saved_results(self):
        saved = json.loads(
            (Path(__file__).resolve().parents[1] / "data/results.json").read_text()
        )

        def compare(a, b):
            if isinstance(a, dict):
                self.assertEqual(set(a), set(b))
                for k, v in a.items():
                    compare(v, b[k])
            else:
                self.assertAlmostEqual(a, b, places=10)

        compare(saved, m.results())


if __name__ == "__main__":
    unittest.main()
