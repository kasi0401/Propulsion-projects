"""Unit tests for Bartz 1D cooling, Gnielinski convection, and 2D throat conduction."""

import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from regen_cooling import (
    ALLOYS,
    COOLANT_LCH4,
    ChannelGeometry,
    solve_regen_cooling_1d,
    solve_throat_rib_2d,
)
from regen_cooling.heating_and_cooling_along_nozzle import gnielinski_coolant

ROOT = Path(__file__).parent.parent
SPEC_PATH = ROOT.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
CONTOUR_PATH = ROOT.parent / "03-de-laval-nozzle-cfd" / "results" / "rao_bell_contour_cad.csv"


class TestRegenCooling(unittest.TestCase):
    def setUp(self) -> None:
        self.spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
        df = pd.read_csv(CONTOUR_PATH)
        self.x = df["x_m"].to_numpy()
        self.r = df["y_m"].to_numpy()

    def test_gnielinski_turbulent_physical_range(self) -> None:
        h_c, f_d, vel, re = gnielinski_coolant(0.484 / 36, 0.002, 0.003, COOLANT_LCH4)
        self.assertGreater(re, 10_000.0)
        self.assertGreater(vel, 3.0)
        self.assertGreater(h_c, 10_000.0)
        self.assertGreater(f_d, 0.01)

    def test_bartz_peak_heat_flux_near_throat(self) -> None:
        res = solve_regen_cooling_1d(self.x, self.r, self.spec, ALLOYS["CuCrZr"], COOLANT_LCH4)
        i_peak_q = int(np.argmax(res.q_flux_mw_m2))
        x_peak_mm = float(res.x_m[i_peak_q] * 1000.0)
        # Peak heat flux must occur right near throat (x = 0 +/- 6 mm)
        self.assertLess(abs(x_peak_mm), 6.0)
        self.assertGreater(res.peak_heat_flux_mw_m2, 5.0)
        self.assertLess(res.energy_balance_error_pct, 1.0)

    def test_inconel_runs_much_hotter_than_copper(self) -> None:
        res_cu = solve_regen_cooling_1d(self.x, self.r, self.spec, ALLOYS["CuCrZr"], COOLANT_LCH4)
        res_in = solve_regen_cooling_1d(self.x, self.r, self.spec, ALLOYS["Inconel 718"], COOLANT_LCH4)
        self.assertGreater(res_in.peak_t_wall_hot_k, res_cu.peak_t_wall_hot_k + 250.0)

    def test_2d_throat_conduction_energy_balance_exact(self) -> None:
        res_1d = solve_regen_cooling_1d(self.x, self.r, self.spec, ALLOYS["CuCrZr"], COOLANT_LCH4)
        i_t = int(np.argmin(self.r))
        r_t = float(self.r[i_t])
        geom = ChannelGeometry()
        w_ch = 2.0 * 3.14159265 * (r_t + geom.wall_thickness_m) / geom.n_channels - geom.rib_thickness_m
        t2d = solve_throat_rib_2d(
            ALLOYS["CuCrZr"],
            geom.wall_thickness_m,
            w_ch,
            geom.channel_height_m,
            geom.rib_thickness_m,
            0.0020,
            float(res_1d.h_gas_w_m2k[i_t]),
            float(res_1d.t_aw_k[i_t]),
            float(res_1d.h_cool_w_m2k[i_t]),
            float(res_1d.t_coolant_k[i_t]),
        )
        self.assertLess(t2d.energy_balance_err_pct, 0.05)
        self.assertGreater(t2d.t_max_hot_k, t2d.t_min_wall_k)


if __name__ == "__main__":
    unittest.main()
