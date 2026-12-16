"""Symbolic checks of null stress, nonzero divergence and all 25 circle Ricci entries."""

import unittest

import sympy as sp

from src.curvature_check import circle, pp_wave


class CurvatureTest(unittest.TestCase):
    def test_null_field_without_assigned_current(self):
        G, source, div, force = pp_wave()
        x, y = sp.symbols("x y", real=True)
        kappa, B, gY = sp.symbols("kappa B g_Y", positive=True)
        self.assertEqual(G, sp.diag(kappa * B**2 / gY**2, 0, 0, 0))
        self.assertEqual((G - source).applyfunc(sp.simplify), sp.zeros(4))
        self.assertEqual(div, sp.Matrix([0, B / sp.sqrt(x**2 + y**2), 0, 0]))
        self.assertEqual(force, sp.zeros(4, 1))

    def test_circle_all_blocks(self):
        actual, expected, invariant, lower = circle()
        x, y = sp.symbols("x y", real=True)
        L = sp.Symbol("L", positive=True)
        self.assertEqual(invariant.expand(), 2 + 6 * x**2 + 2 * y**2)
        self.assertEqual(lower, sp.Matrix([-1, 0, -2, 1]))
        self.assertEqual(actual[0, 4], -L / 2)
        self.assertEqual((actual - expected).applyfunc(sp.simplify), sp.zeros(5))
