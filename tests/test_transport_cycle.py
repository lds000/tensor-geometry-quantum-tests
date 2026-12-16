"""Independent matrix, spectral and measurement checks of the companion note."""

import json
from math import comb
from pathlib import Path
import unittest

import numpy as np

from src.transport_cycle import (
    bell_loss,
    clock_loss,
    bounded_loss,
    rejection_threshold,
    commutator_score,
    composition_residual,
    holonomy,
    mass_matrix,
    phase_spectrum,
    report,
    triangle,
)


class CycleTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(31123)

    def unitary(self, d):
        a, b = self.rng.normal(size=(2, d, d))
        return np.linalg.qr(a + 1j * b)[0]

    def test_mass_eigenvalues_and_trace(self):
        for d in (1, 2, 3):
            for n in range(3, 8):
                links = [self.unitary(d) for _ in range(n)]
                loop = holonomy(links)
                w = 0.67
                eigen = np.linalg.eigvalsh(mass_matrix(links, [w] * n))
                np.testing.assert_allclose(
                    eigen, phase_spectrum(loop, n, w), atol=1e-12
                )
                for k in range(1, n + 1):
                    prediction = n * d**2 * comb(2 * k, k)
                    if k == n:
                        prediction += 2 * (-1) ** n * n * abs(np.trace(loop)) ** 2
                    np.testing.assert_allclose(
                        sum((eigen / w) ** k), prediction, rtol=2e-13
                    )

    def test_weighted_first_difference_and_frame_change(self):
        for n in range(3, 8):
            d = 3
            links = [self.unitary(d) for _ in range(n)]
            g = [self.unitary(d) for _ in range(n)]
            changed = [g[(j + 1) % n] @ u @ g[j].conj().T for j, u in enumerate(links)]
            w = self.rng.uniform(0.7, 1.3, n)
            loop = holonomy(links)
            np.testing.assert_allclose(holonomy(changed), g[0] @ loop @ g[0].conj().T)
            eigen = np.linalg.eigvalsh(mass_matrix(links, w))
            transformed = np.linalg.eigvalsh(mass_matrix(changed, w))
            reference = np.linalg.eigvalsh(mass_matrix([np.eye(d)] * n, w))
            np.testing.assert_allclose(eigen, transformed, atol=1e-12)
            for k in range(1, n + 1):
                prediction = 0
                if k == n:
                    prediction = (
                        2
                        * (-1) ** n
                        * n
                        * np.prod(w)
                        * (abs(np.trace(loop)) ** 2 - d**2)
                    )
                self.assertAlmostEqual(
                    sum(eigen**k) - sum(reference**k), prediction, delta=1e-8
                )

    def test_blind_to_center(self):
        u = self.unitary(3)
        v = np.exp(0.6j) * u
        self.assertAlmostEqual(bell_loss(u), bell_loss(v))
        a, b = self.unitary(3), self.unitary(3)
        np.testing.assert_allclose(
            mass_matrix([a, b, u], [1] * 3), mass_matrix([a, b, v], [1] * 3), atol=1e-14
        )

    def test_triangle_readouts(self):
        for w in (0.2, 1, 4):
            for phi in np.linspace(-np.pi, 2 * np.pi, 29):
                info = triangle(phi, w)
                self.assertAlmostEqual(info["bell_loss"], np.sin(phi / 2) ** 2)
                self.assertAlmostEqual(info["loss_from_masses"], info["bell_loss"])
                self.assertAlmostEqual(info["ratio_m4_to_m2_squared"], 1.5)
        for angle, expected in (
            (0, [0] * 4 + [3] * 8),
            (np.pi, [0] * 2 + [1] * 4 + [3] * 4 + [4] * 2),
        ):
            np.testing.assert_allclose(
                triangle(angle)["mass_squared"], expected, atol=1e-12
            )

    def test_log_clock(self):
        gaps = np.pi * (1 / np.log(2) + np.array([1, -1]) / np.log(3))
        for s in (2, 3):
            self.assertAlmostEqual(*clock_loss(gaps, s))
        self.assertGreater(np.ptp(clock_loss(gaps, 5)), 0.84)
        for delta in self.rng.uniform(0, 100, 30):
            losses = clock_loss(delta, [2, 3, 6, 12])
            self.assertAlmostEqual(composition_residual(*losses[:3]), 0)
            self.assertAlmostEqual(commutator_score(*losses), 0)

    def test_held_out_prediction_and_threshold(self):
        for delta in np.linspace(-np.pi / np.log(2), np.pi / np.log(2), 43):
            self.assertAlmostEqual(
                bounded_loss(clock_loss(delta, 2), 5), clock_loss(delta, 5)
            )
        self.assertTrue(0.9386 < bounded_loss(0.29, 5) < bounded_loss(0.31, 5) < 0.9607)
        self.assertAlmostEqual(rejection_threshold(1000, 0.05), 0.6044936018659217)

    def test_noncommuting_witness(self):
        for _ in range(50):
            a, b = self.unitary(2), self.unitary(2)
            losses = [bell_loss(u) for u in (a, b, b @ a, b @ a @ a)]
            self.assertAlmostEqual(
                commutator_score(*losses), np.linalg.norm(a @ b - b @ a) ** 2 / 2
            )
        # This pair passes the three-label test despite not commuting.
        x, z = np.array([[0, 1], [1, 0]]), np.diag([1, -1])
        a, b = [(np.eye(2) + 1j * np.sqrt(2) * u) / np.sqrt(3) for u in (x, z)]
        p = [bell_loss(u) for u in (a, b, b @ a, b @ a @ a)]
        self.assertAlmostEqual(composition_residual(*p[:3]), 0)
        self.assertAlmostEqual(commutator_score(*p), 16 / 9)

    def test_archive(self):
        path = Path(__file__).resolve().parents[1] / "data" / "transport_cycle.json"
        self.assertEqual(json.loads(path.read_text(encoding="utf-8")), report())


if __name__ == "__main__":
    unittest.main()
