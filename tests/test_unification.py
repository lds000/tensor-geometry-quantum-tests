"""Reconstruct the Study 5 traces, inverse problem and bounds independently."""

import itertools
import json
from pathlib import Path
import unittest

import numpy as np
import sympy as sy
from scipy.integrate import quad
from scipy.optimize import linprog
from scipy.special import expit

from src.unification import (
    BETA,
    DATA,
    WIDTH,
    ENTROPY_RATIO,
    H,
    N,
    V,
    M_BAR,
    admissible,
    analytic_weights,
    best_uniform,
    bounds,
    from_subsets,
    gauge_only,
    inputs,
    interval,
    rank,
    recall_bound,
    report,
    scale,
    sector_indices,
    tower,
)


class UnificationTest(unittest.TestCase):
    def test_pool_capacity_and_sharp_boundary(self):
        self.assertTrue(admissible((3, 2)))
        self.assertFalse(admissible((3, 3)))
        self.assertFalse(admissible((2, 2, 3)))
        self.assertFalse(admissible((2, 2, 2, 3)))
        self.assertTrue(admissible((4, 3), 2 / 3))
        for k in range(4, 150):
            self.assertLessEqual(recall_bound(k, 2), 2 / 3)
        self.assertEqual(report()["selected_blocks_up_to_8"], [[2, 3]])

    def test_anomaly_traces(self):
        gen = np.random.default_rng(500)
        for n in range(4, 11):
            states = tower(n)
            for _ in range(6):
                h = gen.integers(-7, 8, n)
                tr = h.sum()
                values = states @ h
                self.assertEqual(values.sum(), 2 ** (n - 2) * tr)
                self.assertEqual(
                    (values**3).sum(), 2 ** (n - 4) * tr * (tr * tr + 3 * h @ h)
                )
                h[-1] -= tr
                self.assertEqual(sum((states @ h) ** 3), 0)

    def test_hypercharge_and_kernel(self):
        states = tower(5)
        y = states @ np.array([-2, -2, -2, 3, 3])
        self.assertEqual(sorted(y), [-4] * 3 + [-3] * 2 + [0] + [1] * 6 + [2] * 3 + [6])
        self.assertEqual(sum(y), 0)
        self.assertEqual(sum(y**3), 0)
        # Color and weak Cartan tests for both mixed anomalies.
        for t in ([1, -1, 0, 0, 0], [0, 0, 0, 1, -1]):
            self.assertEqual(sum(y * (states @ t) ** 2), 0)
        self.assertEqual(sum(states[:, 3:].sum(axis=1) == 1) // 2, 4)
        # Central parameters zeta3^i, (-1)^j and exp(2 pi i k/6).
        kernel = []
        for i, j, k in itertools.product(range(3), range(2), range(6)):
            phase = np.array([2 * i - 2 * k] * 3 + [3 * j + 3 * k] * 2)
            if np.all((states @ phase) % 6 == 0):
                kernel.append((i, j, k))
        self.assertEqual(sorted(kernel), sorted((k % 3, k % 2, k) for k in range(6)))

    def test_indices_by_enumeration(self):
        for c, w in itertools.product([0.02, 0.6, 1.0, 4.0, 25.0], repeat=2):
            dim, indices = from_subsets(c, w)
            np.testing.assert_allclose(dim, rank(c, w), rtol=1e-12)
            np.testing.assert_allclose(indices, sector_indices(c, w), rtol=1e-12)
        np.testing.assert_allclose(sector_indices(1, 1), [2] * 3)

    def test_symbolic_certificate(self):
        c, w = sy.symbols("c w")
        # Rational exponents and independent traces on the occupation basis.
        states = tower(5)
        idx = sy.zeros(3, 1)
        r = 0
        for a, b, d, e, f in states.tolist():
            weight = c ** (a + b + d) * w ** (e + f)
            r += weight
            idx += weight * sy.Matrix(
                [
                    sy.Rational((-2 * (a + b + d) + 3 * (e + f)) ** 2, 60),
                    sy.Rational((e - f) ** 2, 4),
                    sy.Rational((a - b) ** 2, 4),
                ]
            )
        self.assertEqual(sy.expand(sy.Matrix(V).dot(idx) - 3 * (c - w) ** 2), 0)
        self.assertEqual(
            sy.expand(
                sy.Matrix(H).dot(idx)
                - (11 * (5 * c - 3 * w) ** 2 + c**2) / 3
                - c**2 * w * (59 * w - 54 * c)
            ),
            0,
        )
        self.assertEqual(
            sy.expand(2 * (idx[1] - idx[2]) - c * (w - c) * (1 - c * w)), 0
        )
        self.assertEqual(
            sy.expand(r - 4 * idx[1] - 6 * idx[2] - (1 + w**2 - 6 * c * w)), 0
        )

    def test_thermal_integral_and_spin_trace(self):
        def density(x):
            return np.log1p(np.exp(-x)) + x * expit(-x)

        integral = quad(lambda x: 2 * x * density(x), 0, np.inf, epsabs=1e-11)[0]
        self.assertAlmostEqual(integral / density(0.0), ENTROPY_RATIO, places=11)
        # Flat spin coefficients for a single component F_12 = 1.
        x = np.array([[0, 1], [1, 0]])
        y = np.array([[0, -1j], [1j, 0]])
        gamma1, gamma2 = np.kron(x, x), np.kron(x, y)
        E = 1j * gamma1 @ gamma2
        self.assertAlmostEqual((np.trace(E @ E) / 2 - 2 * 4 / 12).real, (2 / 3) * 2)

    def test_minimax_by_linear_program(self):
        self.assertAlmostEqual(H @ BETA, 0)
        self.assertAlmostEqual(N @ BETA, 0)
        self.assertAlmostEqual(V @ BETA, 44)
        mat = np.column_stack([np.ones(3), BETA])
        constraints = np.column_stack([np.vstack([mat, -mat]), -np.ones(6)])
        sol = linprog([0, 0, 1], A_ub=constraints, b_ub=np.r_[inputs(), -inputs()])
        self.assertTrue(sol.success)
        self.assertAlmostEqual(sol.fun, best_uniform()["minimum_max_shift"])
        self.assertAlmostEqual(sol.x[1], best_uniform()["t"])

    def test_analytic_family_and_sharp_limit(self):
        lo, hi = interval()
        for t in np.linspace(lo + 1e-5, hi - 1e-5, 120):
            c, w, C = analytic_weights(t)
            self.assertTrue(c > w > 0 and c * w > 1 and C > 0)
            np.testing.assert_allclose(
                C * sector_indices(c, w), inputs() - BETA * t, rtol=1e-9
            )
            self.assertLess(C * rank(c, w), bounds()["C_rank_upper"])
        for t in [0, lo, hi, 5]:
            with self.assertRaises(ValueError):
                analytic_weights(t)
        c, w, C = analytic_weights(hi - 1e-9)
        self.assertAlmostEqual(C * rank(c, w), bounds()["C_rank_upper"], delta=1e-5)
        numerical = gauge_only()
        np.testing.assert_allclose(
            analytic_weights(3), [numerical[k] for k in ("c", "w", "C")], rtol=1e-11
        )

    def test_stress_box(self):
        d = bounds(3, 0.30)
        for sign in itertools.product([-1, 1], repeat=7):
            data = DATA + 3 * WIDTH * sign[:4]
            a = inputs(data) + 0.30 * np.array(sign[4:])
            t = (V @ a) / 44
            lim = a - BETA * t
            self.assertLessEqual(H @ lim, d["h_max"] + 1e-9)
            self.assertLessEqual(scale(t, data[3]), d["scale_upper_GeV"] * 1.0000001)
            self.assertGreaterEqual(lim[1] - lim[2], d["a2_minus_a3_lower"] - 1e-10)
            self.assertLessEqual(4 * lim[1] + 6 * lim[2], d["C_rank_upper"] + 1e-10)
        self.assertLess(d["h_max"], 0)
        self.assertGreater(d["a2_minus_a3_lower"], 0)
        self.assertGreater(M_BAR / d["entropy_gravity_upper_GeV"], 3600)
        self.assertGreater(bounds()["observed_to_upper_bound"], 6081)
        with self.assertRaises(ValueError):
            bounds(3, 0.4)

    def test_archive(self):
        saved = Path(__file__).resolve().parents[1] / "data" / "unification.json"
        self.assertEqual(json.loads(saved.read_text(encoding="utf8")), report())


if __name__ == "__main__":
    unittest.main()
