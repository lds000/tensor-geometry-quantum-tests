"""Determinants, sharp examples and negative controls for the second study."""

import json
import unittest
from pathlib import Path

import numpy as np

from src.reconstruction import (
    AXIS,
    certificate,
    checks,
    normalized,
    pauli,
    record,
    worst_case,
)


class ReconstructionTest(unittest.TestCase):
    def test_ensembles_and_discrimination(self):
        z = np.array([0.0, 0.0, 1.0])
        phi = 2 * np.pi * np.arange(3) / 3
        trine = np.column_stack([np.cos(phi), np.sin(phi), np.zeros(3)])
        np.testing.assert_allclose(record([z], [1]), 0, atol=1e-15)
        np.testing.assert_allclose(record([z, -z], [1, 1]), 1)
        np.testing.assert_allclose(record(trine, [1, 1, 1]), 1)
        np.testing.assert_allclose(record([z, [np.sqrt(0.75), 0, 0.5]], [1, 1]), 0.25)
        self.assertGreater(np.linalg.norm(trine[1] - trine[0]) * 3 / 4, 1)

    def test_sharp_six_direction_bound(self):
        for delta in np.linspace(0, 1, 101):
            with self.subTest(delta=delta):
                q, loss = certificate(delta)
                M = worst_case(delta)
                inputs = normalized(M)
                self.assertLessEqual(np.linalg.norm(M, 2), 1 + 1e-14)
                for sign in [-1, 1]:
                    v = sign * inputs @ M.T
                    self.assertTrue(np.all(sign * v.diagonal() >= 1 - delta - 1e-14))
                self.assertAlmostEqual(np.linalg.norm(M @ AXIS), q)
                self.assertAlmostEqual(1 - np.linalg.norm(M @ AXIS) ** 2, loss)
                self.assertAlmostEqual(np.linalg.norm(M - np.eye(3), 2), 1 - q)
                self.assertAlmostEqual(
                    np.linalg.norm(pauli((M.T - np.eye(3)) @ AXIS), 2), 1 - q
                )
        with self.assertRaises(ValueError):
            certificate(-0.1)

    def test_drift_and_rotations(self):
        rng = np.random.default_rng(80)
        # Non-centered ellipsoid inside the ball. Row norm is 1-t, bias t.
        for t in [0.001, 0.01, 0.05, 0.08]:
            b = t * np.ones(3)
            G = (1 - t) * (np.eye(3) - t * np.ones((3, 3)))
            R, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            M = np.linalg.cholesky(G) @ R
            delta = 2 * t
            q, loss = certificate(delta)
            np.testing.assert_allclose(np.linalg.norm(M, axis=1) - abs(b), 1 - delta)
            U, h, Vt = np.linalg.svd(M)
            self.assertGreaterEqual(h.min(), q + np.linalg.norm(b) - 1e-14)
            r = normalized(rng.normal(size=(600, 3))) * rng.random((600, 1))
            speed = r @ M.T + b
            self.assertLessEqual(np.linalg.norm(speed, axis=1).max(), 1)
            self.assertLessEqual(
                np.linalg.norm(speed - r @ (U @ Vt).T, axis=1).max(), 1 - q
            )
            self.assertLessEqual(np.max(abs(np.sum(speed**2 - r**2, axis=1))), loss)

    def test_finite_window_includes_change_of_direction(self):
        a = np.eye(3)
        w = np.array([0.1, 0.4, 0.5])
        r = w @ a
        self.assertAlmostEqual(1 - r @ r, w @ np.sum((a - r) ** 2, axis=1))
        self.assertAlmostEqual(record(a, w)[2], 0.58)

    def test_dirac_mass_shell(self):
        tau = pauli(np.eye(3))
        p = np.array([0.4, -0.7, 0.2])
        mu = 0.6
        matrices = np.array([np.kron(tau[2], s) for s in tau])
        H = np.kron(tau[2], pauli(p)) + mu * np.kron(tau[0], np.eye(2))
        E, v = np.linalg.eigh(H)
        np.testing.assert_allclose(E**2, mu**2 + p @ p)
        velocity = (v[:, -1].conj() @ matrices @ v[:, -1]).real
        np.testing.assert_allclose(velocity, p / E[-1])
        self.assertAlmostEqual(1 - velocity @ velocity, (mu / E[-1]) ** 2)

    def test_saved_examples_and_invariance(self):
        data = Path(__file__).resolve().parents[1] / "data" / "reconstruction.json"
        saved = json.loads(data.read_text(encoding="utf-8"))
        report = checks()
        for key in ("seed", "ensembles"):
            self.assertEqual(saved[key], report[key])
        for key in report:
            if key.startswith("max_"):
                self.assertLess(report[key], 1e-13)
                self.assertLess(saved[key], 1e-13)
        for row, ref in zip(
            report["sharp_examples"], saved["sharp_examples"], strict=True
        ):
            for key in ref:
                self.assertAlmostEqual(row[key], ref[key], places=12)


if __name__ == "__main__":
    unittest.main()
