"""Centrifugal, aerodynamic bending, thermal stress, tip stretch & Campbell analysis."""

from dataclasses import dataclass
import math
from typing import Dict

import numpy as np

from .velocity_triangles_and_blade_angles import RotorDesign


@dataclass(frozen=True)
class BladeAlloy:
    name: str
    density_kg_m3: float
    youngs_modulus_pa: float
    yield_strength_pa: float
    t_max_service_k: float
    color: str
    note: str


BLADE_ALLOYS: Dict[str, BladeAlloy] = {
    "Al 7075-T6": BladeAlloy(
        name="Al 7075-T6",
        density_kg_m3=2810.0,
        youngs_modulus_pa=71.7e9,
        yield_strength_pa=503.0e6,
        t_max_service_k=400.0,
        color="#d95f02",
        note="Light, cheap, weak at elevated compressor temps",
    ),
    "Ti-6Al-4V": BladeAlloy(
        name="Ti-6Al-4V",
        density_kg_m3=4430.0,
        youngs_modulus_pa=113.8e9,
        yield_strength_pa=880.0e6,
        t_max_service_k=620.0,
        color="#0b6e99",
        note="Gold-standard front HPC & fan rotor alloy (high strength/weight!)",
    ),
    "Inconel 718": BladeAlloy(
        name="Inconel 718",
        density_kg_m3=8190.0,
        youngs_modulus_pa=200.0e9,
        yield_strength_pa=1035.0e6,
        t_max_service_k=950.0,
        color="#1b9e77",
        note="Heavy nickel superalloy — used in hot aft HPC & turbine stages",
    ),
}


@dataclass(frozen=True)
class StressResult:
    alloy: BladeAlloy
    radii_m: np.ndarray
    area_m2: np.ndarray
    sigma_cf_mpa: np.ndarray       # Centrifugal pull stress along span [MPa]
    sigma_bend_mpa: np.ndarray     # Aerodynamic bending stress along span [MPa]
    sigma_total_mpa: np.ndarray    # Combined peak tensile stress (root!) [MPa]
    sigma_cf_root_hand_mpa: float  # Analytical constant-taper cross-check [MPa]
    root_total_mpa: float
    safety_factor: float
    tip_radial_stretch_mm: float   # Must stay well below tip clearance (~0.5-1.0 mm)!
    first_bending_hz: float        # Rayleigh estimate of 1st flapwise bending mode
    blade_mass_grams: float


def compute_blade_stresses(
    rotor: RotorDesign, alloy: BladeAlloy, aero_force_scale: float = 1.0
) -> StressResult:
    """Compute spanwise centrifugal + aero bending + tip stretch + 1st modal frequency.

    Uses exact numerical integration from tip -> hub for centrifugal pull,
    cantilever beam bending from stage pressure load (scaled by aero_force_scale),
    and Rayleigh quotient for the rotating-adjusted 1st bending natural frequency.
    """
    rs = np.array([st.radius_m for st in rotor.stations], dtype=float)
    chords = np.array([st.chord_m for st in rotor.stations], dtype=float)
    trs = np.array([st.thickness_ratio for st in rotor.stations], dtype=float)
    dp_arr = np.array([st.pressure_rise_pa for st in rotor.stations], dtype=float)

    # Approximate NACA-4 airfoil cross-sectional area ≈ 0.685 * chord^2 * (t/c)
    area = 0.685 * (chords**2) * trs
    # Approximate section modulus about flapwise axis Z ≈ 0.095 * chord * t_max^2
    t_max = chords * trs
    sec_mod = 0.095 * chords * (t_max**2)
    i_flap = sec_mod * (0.5 * t_max)

    omega = rotor.omega_rad_s
    rho = alloy.density_kg_m3
    n = len(rs)

    # Exact numerical integral from tip back down to r for centrifugal force F_cf(r)
    f_cf = np.zeros(n)
    blade_vol = 0.0
    for i in range(n - 2, -1, -1):
        dr = rs[i + 1] - rs[i]
        integrand = 0.5 * (area[i] * rs[i] + area[i + 1] * rs[i + 1])
        f_cf[i] = f_cf[i + 1] + rho * (omega**2) * integrand * dr
        blade_vol += 0.5 * (area[i] + area[i + 1]) * dr
    sigma_cf = f_cf / area  # [Pa]

    # Hand-calc analytical check: uniform average area -> sigma_root = 0.5*rho*w^2*(rt^2 - rh^2)
    sigma_cf_hand_avg = 0.5 * rho * (omega**2) * (rotor.r_tip_m**2 - rotor.r_hub_m**2)
    # Taper correction factor = (A_avg / A_root)
    a_avg = blade_vol / (rotor.r_tip_m - rotor.r_hub_m)
    sigma_cf_hand = sigma_cf_hand_avg * (a_avg / area[0])

    # Aerodynamic bending moment from stage ΔP distributed over chord * span
    # (Tangential + axial resultant force per unit span ~ 0.65 * dP * chord)
    q_aero = 0.65 * dp_arr * chords * aero_force_scale  # [N/m]
    moment = np.zeros(n)
    for i in range(n - 1):
        r_arm = rs[i + 1 :] - rs[i]
        if len(r_arm) >= 2:
            moment[i] = float(np.trapezoid(q_aero[i + 1 :] * r_arm, rs[i + 1 :]))
    sigma_bend = moment / sec_mod  # [Pa]

    # Combined peak tensile stress (root LE/pressure side)
    sigma_tot = sigma_cf + sigma_bend

    # Elastic radial tip elongation: integral(sigma_cf / E dr)
    tip_stretch_m = float(np.trapezoid(sigma_cf / alloy.youngs_modulus_pa, rs))

    # Static 1st cantilever bending frequency + Southwell centrifugal stiffening!
    span = rotor.r_tip_m - rotor.r_hub_m
    ei_root = alloy.youngs_modulus_pa * i_flap[0]
    m_per_m_avg = (rho * blade_vol) / span
    f0_static = (3.516 / (2.0 * math.pi * span**2)) * math.sqrt(ei_root / m_per_m_avg)
    # Southwell stiffening: f_rot^2 = f0^2 + B * (omega/(2*pi))^2 (B ~ 1.73 for twisted blade)
    f_rev = rotor.rpm / 60.0
    f1_rot = math.sqrt(f0_static**2 + 1.73 * f_rev**2)

    return StressResult(
        alloy=alloy,
        radii_m=rs,
        area_m2=area,
        sigma_cf_mpa=sigma_cf / 1e6,
        sigma_bend_mpa=sigma_bend / 1e6,
        sigma_total_mpa=sigma_tot / 1e6,
        sigma_cf_root_hand_mpa=sigma_cf_hand / 1e6,
        root_total_mpa=float(sigma_tot[0] / 1e6),
        safety_factor=float(alloy.yield_strength_pa / sigma_tot[0]),
        tip_radial_stretch_mm=tip_stretch_m * 1000.0,
        first_bending_hz=f1_rot,
        blade_mass_grams=rho * blade_vol * 1000.0,
    )
