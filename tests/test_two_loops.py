"""Independent matrix, polynomial, symmetry and perturbation checks."""

from itertools import product
import json
from pathlib import Path
import unittest

import numpy as np
import sympy as sy

from src.two_loops import (
    EDGES,
    PAULI,
    certificate,
    commutator_score,
    error_radius,
    examples,
    from_losses,
    h,
    inverse,
    laplacian,
    levels,
    links,
    measurements,
    report,
    turn,
)


class TwoLoopsTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(4019)

    def unitary(self):
        a, b = self.rng.normal(size=(2, 2, 2))
        return np.linalg.qr(a + 1j * b)[0]

    def test_independent_spectrum_and_moments(self):
        for _ in range(60):
            a, b = self.unitary(), self.unitary()
            p = measurements(a, b)
            measured = from_losses(p)
            direct = np.linalg.eigvalsh(laplacian(links(a, b)))
            np.testing.assert_allclose(direct, measured, atol=5e-12, rtol=0)
            scale = self.rng.uniform(0.1, 10.0)
            np.testing.assert_allclose(
                inverse(scale * direct),
                (scale, p[0] + p[1], commutator_score(*p)),
                atol=1e-10,
                rtol=0,
            )

    def test_frame_changes_and_center(self):
        for _ in range(12):
            g = [self.unitary() for _ in range(5)]
            u = links(self.unitary(), self.unitary())
            v = [
                np.exp(1j * self.rng.normal()) * g[j] @ link @ g[i].conj().T
                for (i, j), link in zip(EDGES, u)
            ]
            np.testing.assert_allclose(
                np.linalg.eigvalsh(laplacian(u)),
                np.linalg.eigvalsh(laplacian(v)),
                atol=1e-12,
            )
            scalar = np.tile(np.array([1.0, 1.0, 0.0, 0.0]), 5)
            np.testing.assert_allclose(laplacian(v) @ scalar, 0, atol=1e-12)

    def test_extreme_cases_and_zero_modes(self):
        i = np.eye(2)
        x, y, z = 1j * PAULI
        for a, b, count in [(i, -i, 4), (x, i, 2), (y, -y, 2), (z, x, 1), (x, y, 1)]:
            values = np.linalg.eigvalsh(laplacian(links(a, b)))
            np.testing.assert_allclose(
                values, from_losses(measurements(a, b)), atol=1e-12
            )
            self.assertEqual(sum(abs(values) < 1e-10), count)
        np.testing.assert_allclose(levels(0), [0, 1, 3, 3, 5])
        np.testing.assert_allclose(
            levels(8), [1, 1, (7 - np.sqrt(17)) / 2, 3, (7 + np.sqrt(17)) / 2]
        )

    def test_sharp_gap_bounds(self):
        for d in np.linspace(0, 4, 21):
            for x, t, target in (
                (np.sqrt(d) / 2, 0, 2 * np.sqrt(d)),
                (1, np.sqrt(1 - d / 4), 4 - 2 * np.sqrt(4 - d)),
            ):
                a = turn(x, [1, 0, 0])
                b = turn(x, [t, np.sqrt(1 - t * t), 0])
                vals = np.linalg.eigvalsh(laplacian(links(a, b)))
                self.assertAlmostEqual(h(vals[1]), target, places=10)

    def test_same_spectrum_different_group(self):
        finite, dense = examples().values()
        for (a, b), losses, score in [
            (finite, [0.75, 0.75, 0.75, 1], 2970.0),
            (dense, [0.6, 0.9, 1, 0.9], 2944.8),
        ]:
            np.testing.assert_allclose(measurements(a, b), losses, atol=1e-14)
            eig = np.linalg.eigvalsh(laplacian(links(a, b)))
            np.testing.assert_allclose(
                eig,
                np.sort(np.concatenate([levels(k) for k in (0, 2, 4, 6)])),
                atol=1e-12,
            )
            weighted = laplacian(links(a, b), (2, 2, 2, 1, 1, 1))
            self.assertAlmostEqual(
                np.trace(np.linalg.matrix_power(weighted, 3)), score, places=8
            )
        # An explicit orbit check for both generators of the finite example.
        vertices = [
            np.einsum("a,aij->ij", t, PAULI)
            for t in product([-1, 1], repeat=3)
            if np.prod(t) == 1
        ]
        for u in finite:
            for v in vertices:
                self.assertTrue(
                    any(np.allclose(u @ v @ u.conj().T, w) for w in vertices)
                )

    def test_third_moment_with_unequal_weights(self):
        for _ in range(22):
            a, b = self.unitary(), self.unitary()
            x, y = measurements(a, b)[:2]
            w = self.rng.uniform(0.3, 2, 6)
            reference = laplacian(links(np.eye(2), np.eye(2)), w)
            actual = laplacian(links(a, b), w)
            shift = np.trace(
                np.linalg.matrix_power(actual, 3) - np.linalg.matrix_power(reference, 3)
            )
            self.assertAlmostEqual(
                shift, 24 * (np.prod(w[:3]) * x + np.prod(w[3:]) * y), places=9
            )

    def test_three_losses_are_ambiguous(self):
        a = turn(2 / 3, [1, 0, 0])
        b = turn(2 / 3, [0, 0, 1])
        p = measurements(a, a)
        q = measurements(a, b)
        np.testing.assert_allclose(p[:3], q[:3])
        self.assertAlmostEqual(commutator_score(*p), 0.0)
        self.assertAlmostEqual(commutator_score(*q), 16 / 9)
        self.assertGreater(from_losses(q)[1], from_losses(p)[1] + 0.1)

    def test_noisy_certificate(self):
        finite, dense = examples().values()
        e = error_radius(4000)
        self.assertFalse(certificate(measurements(*finite), e))
        self.assertFalse(certificate(measurements(*dense), 0.11))
        for signs in product((-1, 1), repeat=4):
            p = np.clip(measurements(*dense) + e * np.array(signs), 0, 1)
            self.assertTrue(certificate(p, e))
        # Central or axis-preserving cases must not qualify.
        self.assertFalse(certificate([1.0, 1.0, 1.0, 1.0], 0))
        self.assertFalse(
            certificate(measurements(np.eye(2), turn(0.62, [1, 0, 0])), 0.001)
        )

    def test_exact_symbolic_moments(self):
        # Newton's identities on the cubic, plus the fixed eigenvalues.
        k, s, d = sy.symbols("k s d")
        r = [3, 8, 34]
        for j in range(3, 7):
            r.append(sy.expand(8 * r[j - 1] - 15 * r[j - 2] + k * r[j - 3]))
        channels = [
            0,
            4 * s,
            2 * (s + sy.sqrt(s * s - d)),
            2 * (s - sy.sqrt(s * s - d)),
        ]

        def moment(j):
            return sy.expand(sum((r[j] + 1 + 3**j).subs(k, x) for x in channels))

        self.assertEqual(moment(3), 720 + 24 * s)
        self.assertEqual(moment(6), 68336 + 13056 * s + 96 * s * s - 24 * d)

    def test_archived_output(self):
        saved = Path(__file__).resolve().parents[1] / "data" / "two_loops.json"
        self.assertEqual(json.loads(saved.read_text(encoding="utf8")), report())


if __name__ == "__main__":
    unittest.main()
