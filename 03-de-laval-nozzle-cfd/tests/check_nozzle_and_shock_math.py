"""Unit tests for De Laval contours, shock physics, MoC, and quasi-1D Euler CFD."""

import math
import unittest

import numpy as np

from nozzle_design import (
    area_mach_ratio,
    build_conical_nozzle,
    build_moc_minimum_length,
    build_rao_bell_nozzle,
    mach_from_area_ratio,
    normal_shock_relations,
    prandtl_meyer,
    solve_flow_regime,
    solve_quasi1d_euler,
    yplus_first_cell_height,
)
from nozzle_design.supersonic_flow_and_shock_math import mach_from_prandtl_meyer


class TestNozzlePhysics(unittest.TestCase):
    def test_area_mach_roundtrip(self) -> None:
        g = 1.2045
        for m in [0.25, 0.7, 1.0, 1.8, 2.8, 4.0]:
            ar = area_mach_ratio(m, g)
            m_back = mach_from_area_ratio(ar, g, supersonic=(m >= 1.0))
            self.assertAlmostEqual(m_back, m, places=6)

    def test_prandtl_meyer_roundtrip(self) -> None:
        g = 1.4
        # Classic textbook check: at M=2.0, gamma=1.4, nu ≈ 26.38 deg
        nu_deg = math.degrees(prandtl_meyer(2.0, g))
        self.assertAlmostEqual(nu_deg, 26.38, delta=0.05)
        for m in [1.2, 2.0, 3.0]:
            nu = prandtl_meyer(m, g)
            self.assertAlmostEqual(mach_from_prandtl_meyer(nu, g), m, places=6)

    def test_normal_shock_textbook_check(self) -> None:
        # Classic textbook check: M1 = 2.0, gamma = 1.4 -> M2=0.5774, P2/P1=4.5, P02/P01=0.7209
        ns = normal_shock_relations(2.0, 1.4)
        self.assertAlmostEqual(ns.m2, 0.5774, delta=1e-3)
        self.assertAlmostEqual(ns.p2_over_p1, 4.5, delta=1e-3)
        self.assertAlmostEqual(ns.p02_over_p01, 0.7209, delta=1e-3)

    def test_rao_bell_shorter_than_conical_and_hits_exit(self) -> None:
        r_t, r_e, r_c = 0.018907, 0.041273, 0.037814
        con = build_conical_nozzle(r_t, r_e, r_c)
        rao = build_rao_bell_nozzle(r_t, r_e, r_c)
        self.assertAlmostEqual(rao.exit_radius_m, float(rao.r_m[-1]), places=6)
        self.assertAlmostEqual(rao.length_diverging_m, 0.80 * (r_e - r_t) / math.tan(math.radians(15.0)), delta=1e-4)
        self.assertLess(rao.length_diverging_m, con.length_diverging_m)
        # Throat radius matches min(r_m)
        self.assertAlmostEqual(float(np.min(rao.r_m)), r_t, delta=1e-5)

    def test_moc_wall_monotonic_and_angle_bounds(self) -> None:
        moc = build_moc_minimum_length(y_throat=0.0189, exit_mach=2.7, gamma=1.2045, n_char=10)
        self.assertTrue(np.all(np.diff(moc.wall_x) > 0.0))
        self.assertTrue(np.all(np.diff(moc.wall_y) > 0.0))
        self.assertGreater(moc.theta_max_deg, 10.0)

    def test_internal_normal_shock_captured_in_1d_solver(self) -> None:
        rao = build_rao_bell_nozzle(0.018907, 0.041273, 0.037814)
        ideal = solve_flow_regime("Ideal", rao.x_m, rao.r_m, 30e5, 3378.0, 101325.0, 1.2045, 410.14)
        severe = solve_flow_regime("Severe Over", rao.x_m, rao.r_m, 30e5, 3378.0, 1500000.0, 1.2045, 410.14)
        self.assertFalse(ideal.has_internal_normal_shock)
        self.assertTrue(severe.has_internal_normal_shock)
        self.assertIsNotNone(severe.shock_x_m)
        self.assertIsNotNone(severe.summerfield_sep_x_m)
        self.assertGreater(severe.shock_m1, 1.0)
        self.assertLess(severe.shock_m2, 1.0)

    def test_quasi1d_euler_converges_and_conserves_mass(self) -> None:
        rao = build_rao_bell_nozzle(0.018907, 0.041273, 0.037814)
        cfd = solve_quasi1d_euler(
            rao.x_m, rao.r_m, 30e5, 3378.0, 101325.0, 1.2045, 410.14, n_cells=80, max_iter=3500
        )
        self.assertLess(cfd.mass_error_pct, 2.5)
        self.assertGreater(float(cfd.mach[-1]), 2.0)

    def test_yplus_positive_micrometer_scale(self) -> None:
        dy = yplus_first_cell_height(1.0, rho=1.5, velocity=1000.0, mu=7e-5, char_length=0.038)
        self.assertGreater(dy, 1e-7)
        self.assertLess(dy, 1e-4)


if __name__ == "__main__":
    unittest.main()
