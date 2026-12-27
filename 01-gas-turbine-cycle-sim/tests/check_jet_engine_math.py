"""Unit tests and analytical textbook benchmarks for cycle_sim."""

import math
import unittest

from cycle_sim import (
    TurbofanConfig,
    TurbojetConfig,
    find_optimal_fpr,
    isa_atmosphere,
    run_turbofan,
    run_turbojet,
    solve_nozzle,
)
from cycle_sim.air_math_and_nozzle_speed import COLD_AIR


class TestAtmosphereAndNozzle(unittest.TestCase):
    def test_isa_sea_level_and_tropopause(self) -> None:
        sl = isa_atmosphere(0.0)
        self.assertAlmostEqual(sl.temperature_k, 288.15, places=4)
        self.assertAlmostEqual(sl.pressure_pa, 101325.0, places=1)
        self.assertAlmostEqual(sl.speed_of_sound_m_s, 340.294, places=2)

        tp = isa_atmosphere(11000.0)
        self.assertAlmostEqual(tp.temperature_k, 216.65, places=4)
        self.assertAlmostEqual(tp.pressure_pa, 22632.06, places=0)

    def test_converging_nozzle_continuity_at_choke(self) -> None:
        p_a = 101325.0
        npr_crit = COLD_AIR.critical_pressure_ratio
        below = solve_nozzle(500.0, p_a * (npr_crit - 1e-4), p_a, COLD_AIR)
        above = solve_nozzle(500.0, p_a * (npr_crit + 1e-4), p_a, COLD_AIR)
        self.assertFalse(below.choked)
        self.assertTrue(above.choked)
        self.assertAlmostEqual(below.exit_mach, 1.0, delta=1e-3)
        self.assertAlmostEqual(above.exit_mach, 1.0, places=8)
        self.assertAlmostEqual(
            below.specific_gross_thrust_n_s_kg,
            above.specific_gross_thrust_n_s_kg,
            delta=0.1,
        )


class TestCycleBenchmarks(unittest.TestCase):
    def test_ideal_turbojet_matches_mattingly_closed_form(self) -> None:
        """Compare station-by-station ideal turbojet against closed-form equation.

        Uses very high Q_R so fuel-to-air ratio f -> 0, matching the constant
        mass-flow assumption of the textbook closed-form ideal Brayton turbojet.
        """
        mach = 0.85
        alt_m = 11000.0
        opr = 16.0
        tit_k = 1500.0
        g = COLD_AIR.gamma

        res = run_turbojet(
            TurbojetConfig.ideal(
                mach=mach,
                altitude_m=alt_m,
                opr=opr,
                tit_k=tit_k,
                qr_j_kg=1.0e11,
                nozzle_type="cd_ideal",
            )
        )
        self.assertTrue(res.feasible)

        atm = isa_atmosphere(alt_m, gamma=g)
        t0 = atm.temperature_k
        a0 = math.sqrt(g * COLD_AIR.R * t0)
        tau_r = 1.0 + 0.5 * (g - 1.0) * mach * mach
        tau_c = opr ** ((g - 1.0) / g)
        tau_lambda = tit_k / t0

        v9_over_a0_sq = (2.0 / (g - 1.0)) * (
            tau_lambda - tau_lambda / (tau_r * tau_c) - tau_r * (tau_c - 1.0)
        )
        f_spec_exact = a0 * (math.sqrt(v9_over_a0_sq) - mach)

        rel_err = abs(res.specific_thrust_n_s_kg - f_spec_exact) / f_spec_exact
        self.assertLess(rel_err, 1e-4)

        # Ideal static Brayton thermal efficiency: 1 - 1 / (tau_r * tau_c)
        eta_th_exact = 1.0 - 1.0 / (tau_r * tau_c)
        self.assertAlmostEqual(res.eta_thermal, eta_th_exact, delta=1e-4)

    def test_efficiency_identity(self) -> None:
        res = run_turbojet(
            TurbojetConfig(mach=0.85, altitude_m=11000.0, opr=20.0, tit_k=1550.0)
        )
        self.assertTrue(res.feasible)
        self.assertAlmostEqual(
            res.eta_overall, res.eta_thermal * res.eta_propulsive, places=10
        )

    def test_turbofan_zero_bypass_matches_turbojet(self) -> None:
        common = dict(
            mach=0.85,
            altitude_m=11000.0,
            opr=25.0,
            tit_k=1600.0,
            eta_c=0.88,
            eta_b=0.98,
            pi_b=0.95,
            pi_n=0.985,
        )
        tj = run_turbojet(
            TurbojetConfig(
                mach=common["mach"],
                altitude_m=common["altitude_m"],
                opr=common["opr"],
                tit_k=common["tit_k"],
                eta_c=common["eta_c"],
                eta_t=0.90,
                eta_b=common["eta_b"],
                eta_m=0.99,
                pi_b=common["pi_b"],
                pi_n=common["pi_n"],
            )
        )
        tf = run_turbofan(
            TurbofanConfig(
                mach=common["mach"],
                altitude_m=common["altitude_m"],
                bypass_ratio=0.0,
                fpr=1.6,
                opr=common["opr"],
                tit_k=common["tit_k"],
                eta_f=0.88,
                eta_c=common["eta_c"],
                eta_t_h=0.90,
                eta_t_l=0.90,
                eta_b=common["eta_b"],
                eta_m_h=0.99,
                eta_m_l=0.99,
                pi_b=common["pi_b"],
                pi_n_core=common["pi_n"],
                pi_n_bypass=common["pi_n"],
            )
        )
        self.assertTrue(tj.feasible and tf.feasible)
        # Splitting compression/expansion across two spools introduces slight
        # stage-reheat shift, so expect close agreement (~1-2%).
        rel_thrust = (
            abs(tf.specific_thrust_n_s_kg - tj.specific_thrust_n_s_kg)
            / tj.specific_thrust_n_s_kg
        )
        rel_tsfc = abs(tf.tsfc_kg_n_s - tj.tsfc_kg_n_s) / tj.tsfc_kg_n_s
        self.assertLess(rel_thrust, 0.025)
        self.assertLess(rel_tsfc, 0.025)

    def test_ideal_turbofan_optimal_velocity_ratio_is_unity(self) -> None:
        base = TurbofanConfig(
            mach=0.80,
            altitude_m=11000.0,
            bypass_ratio=5.0,
            fpr=1.5,
            opr=30.0,
            tit_k=1550.0,
            qr_j_kg=1.0e11,
            eta_f=1.0,
            eta_c=1.0,
            eta_t_h=1.0,
            eta_t_l=1.0,
            eta_b=1.0,
            eta_m_h=1.0,
            eta_m_l=1.0,
            pi_d=1.0,
            pi_b=1.0,
            pi_n_core=1.0,
            pi_n_bypass=1.0,
            cold_gas=COLD_AIR,
            hot_gas=COLD_AIR,
            nozzle_type="cd_ideal",
        )
        opt = find_optimal_fpr(base, fpr_min=1.2, fpr_max=5.0, samples=300)
        self.assertIsNotNone(opt)
        assert opt is not None
        self.assertAlmostEqual(opt.velocity_ratio, 1.0, delta=0.02)

    def test_afterburner_increases_thrust_and_tsfc(self) -> None:
        dry = run_turbojet(
            TurbojetConfig(mach=0.9, altitude_m=11000.0, opr=18.0, tit_k=1500.0)
        )
        wet = run_turbojet(
            TurbojetConfig(
                mach=0.9,
                altitude_m=11000.0,
                opr=18.0,
                tit_k=1500.0,
                afterburner_temp_k=1950.0,
            )
        )
        self.assertTrue(dry.feasible and wet.feasible)
        self.assertGreater(wet.specific_thrust_n_s_kg, dry.specific_thrust_n_s_kg)
        self.assertGreater(wet.tsfc_kg_n_s, dry.tsfc_kg_n_s)

    def test_infeasible_guards(self) -> None:
        bad_tit = run_turbojet(
            TurbojetConfig(mach=0.0, altitude_m=0.0, opr=40.0, tit_k=700.0)
        )
        self.assertFalse(bad_tit.feasible)

        bad_opr = run_turbofan(
            TurbofanConfig(
                mach=0.8, altitude_m=11000.0, bypass_ratio=5.0, fpr=2.0, opr=1.8, tit_k=1500.0
            )
        )
        self.assertFalse(bad_opr.feasible)


if __name__ == "__main__":
    unittest.main()
