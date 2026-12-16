"""Diagnostics for the local response theorem and the compact scalar bounds."""

import json
import unittest
from pathlib import Path

import numpy as np

from src.interaction import (
    NULLS,
    null_design,
    response_check,
    route_comparison,
    torus,
    floor,
    benchmark,
    report,
)


class InteractionTest(unittest.TestCase):
    def test_loop_norm(self):
        # For exp(-ih sigma_x), exp(-ih sigma_y) the group commutator
        # has normalized trace 1 - 2*sin(h)^4, so p_dark=sin(h)^4.
        for h in (0.4, 0.1, 0.025):
            exact = -4 * np.log1p(-(np.sin(h) ** 4)) / h**4
            self.assertAlmostEqual(route_comparison(h), exact, places=11)
        self.assertAlmostEqual(route_comparison(0.001), 4, delta=1e-5)

    def test_nine_and_six_directions(self):
        self.assertEqual(np.linalg.matrix_rank(null_design()[:6]), 6)
        self.assertEqual(np.linalg.matrix_rank(null_design()), 9)
        k = np.column_stack([np.ones(len(NULLS)), NULLS])
        D = np.arange(16).reshape(4, 4)
        D = D + D.T + 3 * np.eye(4)
        y = np.einsum("ia,ab,ib->i", k, D, k)
        rep = D - D[0, 0] * np.diag([1, -1, -1, -1])
        sol = np.linalg.solve(null_design(), y)
        np.testing.assert_allclose(sol, rep[np.triu_indices(4)][1:], atol=1e-13)
        for j in (4, 5, 7):
            self.assertAlmostEqual(
                np.sum(abs(np.linalg.inv(null_design())[j])), 1 + np.sqrt(2)
            )

    def test_local_readout(self):
        d = response_check()
        self.assertLess(d["probe_divergence_error"], 1e-14)
        self.assertLess(d["reconstruction_error"], 1e-14)
        self.assertAlmostEqual(d["tetrahedral_error_gain"], np.sqrt(3))

    def test_scale(self):
        d = benchmark()
        self.assertAlmostEqual(d["electron_scale_ratio"] / 1e21, 1.02049, places=5)
        self.assertAlmostEqual(d["minimum_scalar_bits"], 139.57951, places=5)
        self.assertAlmostEqual(
            d["max_90_percent_volume_fraction"] * 1e42, 9.60244, places=5
        )

    def test_circle_control(self):
        r = torus(contrast=0, n=16)
        self.assertAlmostEqual(r["R_squared"], 1)
        self.assertLess(sum(r["weights"]), 1e-20)
        self.assertAlmostEqual(r["lowest_even_neutral_squared"], 1 / 25)

    def test_spectral_bounds(self):
        for B in [0.35, 2.0, 5.0, 12.0]:
            r = torus(B=B, n=48)
            with self.subTest(B=B):
                self.assertAlmostEqual(r["zero_mode_weight"], 1, places=10)
                self.assertLess(r["mode_energy_error"], 2e-10)
                self.assertLess(abs(r["omitted_density_weight"]), 2e-10)
                self.assertLessEqual(
                    r["R_squared"] * r["overlap_amplitude"] ** 2, 1 + 1e-12
                )
                self.assertGreaterEqual(
                    r["weighted_light_sum"] + 1e-12, r["predicted_floor"]
                )
                self.assertGreaterEqual(
                    r["light_weight"] + 1e-12, r["weighted_light_sum"]
                )
                self.assertTrue(
                    np.all(
                        r["susceptibility"] + 1e-12
                        >= floor(r["s_over_M2"], r["R_squared"])
                    )
                )
                if r["R_squared"] > 1:
                    self.assertLess(r["lowest_even_neutral_squared"], r["M_squared"])
        self.assertGreater(torus()["R_squared"], 1.3)

    def test_saved_report_and_convergence(self):
        doc = Path(__file__).resolve().parents[1] / "data" / "interaction.json"
        saved = json.loads(doc.read_text(encoding="utf8"))
        now = report()
        for a, b in zip(saved["torus"], now["torus"], strict=True):
            for k in a:
                self.assertAlmostEqual(a[k], b[k], delta=1e-9)
        for name in ("CODATA_2022", "null_probes"):
            for key, val in now[name].items():
                np.testing.assert_allclose(
                    val,
                    saved[name][key],
                    rtol=1e-10,
                    atol=1e-13 if name == "null_probes" else 0,
                )
        for a, b in zip(saved["route_cost"], now["route_cost"], strict=True):
            self.assertAlmostEqual(a["cost"], b["cost"], delta=1e-10)
        for k in ["M_squared", "weighted_light_sum", "light_weight"]:
            self.assertAlmostEqual(now["torus"][1][k], now["torus"][2][k], delta=1e-10)


if __name__ == "__main__":
    unittest.main()
