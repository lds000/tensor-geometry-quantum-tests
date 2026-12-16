"""Verify the lift and recover the source from the linearized Einstein tensor."""

import unittest

import sympy as sp

from src.jet_check import COORDS, ETA, box, divergence, grades, lift, source, t, x, y, z


class LiftTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.S = source()
        cls.H = lift(cls.S)

    def test_exact_polynomial_equations(self):
        self.assertEqual(self.S, self.S.T)
        self.assertEqual(grades(self.S), [1, 2])
        self.assertEqual(divergence(self.S), sp.zeros(4, 1))
        self.assertEqual(self.H, self.H.T)
        self.assertEqual(grades(self.H), [3, 4])
        self.assertEqual(divergence(self.H), sp.zeros(4, 1))
        self.assertEqual((box(self.H) + 2 * self.S).expand(), sp.zeros(4))

    def test_initial_data(self):
        value = sp.diag(-(x**4) / 6 + x**2 * z**2 - 4 * x**2 * z, 0, 0, 0)
        slope = sp.diag(0, 6 * x * z, 8 * y * z, 4 * z**2 - 2 * z**3 / 3)
        self.assertEqual(self.H.subs(t, 0), value)
        self.assertEqual(self.H.diff(t).subs(t, 0), slope)

    def test_original_metric_equation(self):
        h = self.H - ETA * sp.trace(ETA * self.H) / 2
        d = divergence(h).jacobian(COORDS)
        ric = (d + d.T - box(h) - sp.hessian(sp.trace(ETA * h), COORDS)) / 2
        einstein = ric - ETA * sp.trace(ETA * ric) / 2
        self.assertEqual((einstein - self.S).expand(), sp.zeros(4))
