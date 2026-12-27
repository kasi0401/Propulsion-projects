"""Unit tests for free-vortex velocity triangles, blade twist, STL & stress physics."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from blade_study import (
    BLADE_ALLOYS,
    build_twisted_blade_stl,
    compute_blade_stresses,
    design_hpc_stage1_rotor,
)

ROOT = Path(__file__).parent.parent
P1_JSON = ROOT.parent / "01-gas-turbine-cycle-sim" / "results" / "saved_jet_engine_numbers_for_project5.json"


class TestAxialBladeStudy(unittest.TestCase):
    def setUp(self) -> None:
        self.p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))
        self.rotor = design_hpc_stage1_rotor(self.p1)

    def test_free_vortex_constant_euler_work(self) -> None:
        works = [s.blade_speed_u_m_s * s.v_theta2_m_s for s in self.rotor.stations]
        for w in works:
            self.assertAlmostEqual(w, self.rotor.work_per_kg_j, delta=1e-2)
        # Blade must twist monotonically from hub to tip (stagger increases with radius)
        staggers = [s.stagger_deg for s in self.rotor.stations]
        self.assertTrue(np.all(np.diff(staggers) > 0.0))

    def test_centrifugal_dominates_and_matches_hand_calc(self) -> None:
        res = compute_blade_stresses(self.rotor, BLADE_ALLOYS["Ti-6Al-4V"])
        err = abs(res.sigma_cf_mpa[0] - res.sigma_cf_root_hand_mpa) / res.sigma_cf_root_hand_mpa
        self.assertLess(err, 0.10)
        # Centrifugal pull dominates aerodynamic bending in high-RPM axial rotors!
        self.assertGreater(res.sigma_cf_mpa[0], 3.0 * res.sigma_bend_mpa[0])
        # Tip stress must be zero (free end!)
        self.assertAlmostEqual(res.sigma_cf_mpa[-1], 0.0, places=6)
        self.assertGreater(res.safety_factor, 1.5)
        self.assertLess(res.tip_radial_stretch_mm, 1.0)

    def test_titanium_beats_inconel_on_centrifugal_safety_factor(self) -> None:
        ti = compute_blade_stresses(self.rotor, BLADE_ALLOYS["Ti-6Al-4V"])
        inc = compute_blade_stresses(self.rotor, BLADE_ALLOYS["Inconel 718"])
        # Because Inconel is 1.85x denser, its centrifugal pull is far higher!
        self.assertGreater(ti.safety_factor, inc.safety_factor)

    def test_blade_stl_export_nonempty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            stl = Path(tmp) / "test_blade.stl"
            tris, rings = build_twisted_blade_stl(self.rotor, stl, n_half=16)
            self.assertGreater(len(tris), 200)
            self.assertEqual(len(rings), len(self.rotor.stations))
            self.assertTrue(stl.exists() and stl.stat().st_size > 10_000)


if __name__ == "__main__":
    unittest.main()
