"""Check the independent Fourier evolution against the proposed packet identities."""

import unittest

import numpy as np

from src.packet_check import check


class PacketTest(unittest.TestCase):
    def test_isotropic_packets(self):
        for entangled, time in [(False, 0), (True, 0), (True, 0.4)]:
            with self.subTest(entangled=entangled, time=time):
                r = check(entangled, time=time)
                self.assertLess(r["norm_error"], 1e-13)
                self.assertLess(r["edge_mass"], 1e-15)

                # Halving the step should quarter the centered difference error.
                def error(k):
                    return np.linalg.norm(r[k] - r["spin"])

                self.assertAlmostEqual(error("coarse") / error("fine"), 4, delta=0.002)
                self.assertLess(error("velocity"), 1e-9)
                self.assertAlmostEqual(r["deficit"], r["four_det"], delta=1e-9)
                if time == 0:
                    self.assertAlmostEqual(
                        r["four_det"], 0.64 if entangled else 0, places=12
                    )

    def test_spatial_resolution(self):
        r = check(True, time=0.4)
        finer = check(True, time=0.4, n=64)
        np.testing.assert_allclose(r["velocity"], finer["velocity"], rtol=0, atol=1e-10)
        self.assertLess(finer["edge_mass"], 1e-15)

    def test_anisotropic_control(self):
        r = check(True, z_speed=0.8)
        np.testing.assert_allclose(r["spin"], [0, 0, 0.6], atol=1e-12)
        np.testing.assert_allclose(r["velocity"], [0, 0, 0.48], atol=1e-9)
        self.assertAlmostEqual(r["deficit"] - r["four_det"], 0.1296, delta=1e-9)
        self.assertLess(r["norm_error"], 1e-13)
