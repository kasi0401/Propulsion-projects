"""Unit tests for equilibrium solver, thermodynamics, and 1D rocket sizing."""

import math
import unittest

import numpy as np

from rocket_sizing import (
    PROPELLANT_PAIRS,
    compute_nozzle_performance,
    estimate_transport_properties,
    size_thrust_chamber,
    solve_chamber_equilibrium,
)
from rocket_sizing.combustion_chemistry_solver import _mixture_elements_and_enthalpy, solve_tp_equilibrium
from rocket_sizing.hot_exhaust_gas_data import SPECIES_LIST


class TestThermoAndEquilibrium(unittest.TestCase):
    def test_nasa7_species_enthalpy_continuity_at_1000k(self) -> None:
        for sp in SPECIES_LIST:
            cp_lo, h_lo, s_lo = sp.properties(999.999)
            cp_hi, h_hi, s_hi = sp.properties(1000.001)
            self.assertAlmostEqual(cp_lo, cp_hi, delta=0.5, msg=f"{sp.name} Cp jump")
            self.assertAlmostEqual(h_lo, h_hi, delta=20.0, msg=f"{sp.name} H jump")
            self.assertAlmostEqual(s_lo, s_hi, delta=0.05, msg=f"{sp.name} S jump")

    def test_element_conservation_and_mole_sum(self) -> None:
        pair = PROPELLANT_PAIRS["LOX/CH4"]
        b, _ = _mixture_elements_and_enthalpy(pair, 3.2)
        n_full, _, eq = solve_tp_equilibrium(3400.0, 30e5, b)
        self.assertAlmostEqual(sum(eq.mole_fractions.values()), 1.0, places=9)
        a_mat = np.array([[s.atoms_c, s.atoms_h, s.atoms_o] for s in SPECIES_LIST]).T
        b_actual = a_mat @ n_full
        for j in range(3):
            self.assertAlmostEqual(b_actual[j], b[j], delta=1e-4)

    def test_isentropic_expansion_preserves_entropy(self) -> None:
        pair = PROPELLANT_PAIRS["LOX/RP-1"]
        perf = compute_nozzle_performance(pair, 2.3, 30e5, 101325.0)
        self.assertAlmostEqual(
            perf.chamber_eq.entropy_j_kg_k,
            perf.exit_eq_shifting.entropy_j_kg_k,
            delta=1.0,
        )
        # Shifting equilibrium must exceed frozen Isp due to recombination heat
        self.assertGreater(perf.isp_sl_shifting_s, perf.isp_sl_frozen_s)
        self.assertGreater(perf.isp_vac_frozen_s, perf.isp_sl_frozen_s)

    def test_nasa_cea_reference_parity(self) -> None:
        for key, pair in PROPELLANT_PAIRS.items():
            perf = compute_nozzle_performance(pair, pair.cea_ref_of, 30e5, 101325.0)
            tc_err = abs(perf.chamber_tc_k - pair.cea_ref_tc_k) / pair.cea_ref_tc_k
            cstar_err = abs(perf.c_star_m_s - pair.cea_ref_cstar_m_s) / pair.cea_ref_cstar_m_s
            isp_err = abs(perf.isp_sl_shifting_s - pair.cea_ref_isp_sl_s) / pair.cea_ref_isp_sl_s
            self.assertLess(tc_err, 0.05, msg=f"{key} Tc error {tc_err:.3%}")
            self.assertLess(cstar_err, 0.03, msg=f"{key} c* error {cstar_err:.3%}")
            self.assertLess(isp_err, 0.03, msg=f"{key} Isp error {isp_err:.3%}")

    def test_chamber_sizing_consistency(self) -> None:
        pair = PROPELLANT_PAIRS["LOX/CH4"]
        perf = compute_nozzle_performance(pair, 3.2, 30e5, 101325.0)
        sz = size_thrust_chamber(perf, thrust_n=5000.0, l_star_m=pair.l_star_m)
        # Verify m_dot_ox + m_dot_fuel = m_dot_total & O/F matches
        self.assertAlmostEqual(sz.mdot_ox_kg_s + sz.mdot_fuel_kg_s, sz.mdot_total_kg_s, places=8)
        self.assertAlmostEqual(sz.mdot_ox_kg_s / sz.mdot_fuel_kg_s, 3.2, places=6)
        # Verify area-diameter consistency
        self.assertAlmostEqual(math.pi * sz.throat_diameter_m**2 / 4.0, sz.throat_area_m2, places=10)
        self.assertAlmostEqual(sz.exit_area_m2 / sz.throat_area_m2, sz.expansion_ratio, places=6)
        # Transport properties positive & physical
        tr = estimate_transport_properties(perf.chamber_eq)
        self.assertGreater(tr["viscosity_pa_s"], 5e-5)
        self.assertLess(tr["viscosity_pa_s"], 2e-4)
        self.assertGreater(tr["prandtl"], 0.4)
        self.assertLess(tr["prandtl"], 1.0)


if __name__ == "__main__":
    unittest.main()
