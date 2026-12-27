"""1D counter-flow regenerative cooling solver (Bartz 1957 + Gnielinski)."""

from dataclasses import dataclass
import math
from typing import Dict

import numpy as np
from scipy.optimize import brentq

from .metal_alloys_and_methane_coolant import Alloy, CoolantProps


@dataclass(frozen=True)
class ChannelGeometry:
    n_channels: int = 36
    wall_thickness_m: float = 0.0012  # Hot-gas inner liner thickness t_w [m]
    channel_height_m: float = 0.0030  # Radial channel height h_ch [m]
    rib_thickness_m: float = 0.0015  # Minimum rib width t_rib [m]


@dataclass(frozen=True)
class AxialCoolingResult:
    alloy: Alloy
    geom: ChannelGeometry
    x_m: np.ndarray  # Chamber -> exit axial coords
    r_m: np.ndarray
    mach: np.ndarray
    q_flux_mw_m2: np.ndarray  # Hot-gas heat flux [MW/m^2]
    h_gas_w_m2k: np.ndarray
    h_cool_w_m2k: np.ndarray
    t_aw_k: np.ndarray
    t_wall_hot_k: np.ndarray  # Peak inner wall temp T_wg [K]
    t_wall_cold_k: np.ndarray  # Coolant-side floor temp T_wc [K]
    t_coolant_k: np.ndarray  # Bulk coolant temp T_c(x) [K]
    p_coolant_bar: np.ndarray
    velocity_coolant_m_s: np.ndarray
    peak_heat_flux_mw_m2: float
    peak_t_wall_hot_k: float
    peak_t_wall_x_mm: float
    margin_to_limit_k: float  # Positive = SAFE, Negative = OVERHEATS!
    coolant_delta_t_k: float
    coolant_delta_p_bar: float
    energy_balance_error_pct: float
    q_total_kw: float


def _area_mach_ratio(mach: float, gamma: float) -> float:
    term = (2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * mach * mach)
    return (1.0 / mach) * (term ** ((gamma + 1.0) / (2.0 * (gamma - 1.0))))


def _mach_from_ar(ar: float, gamma: float, supersonic: bool) -> float:
    if abs(ar - 1.0) < 1e-7:
        return 1.0
    fn = lambda m: _area_mach_ratio(m, gamma) - ar
    if supersonic:
        hi = 5.0
        while fn(hi) < 0.0:
            hi *= 2.0
        return float(brentq(fn, 1.0 + 1e-7, hi, xtol=1e-9))
    return float(brentq(fn, 1e-5, 1.0 - 1e-7, xtol=1e-9))


def bartz_h_gas(
    d_t: float,
    r_curv_throat: float,
    pc_pa: float,
    c_star: float,
    mu_0: float,
    cp_0: float,
    pr_0: float,
    tc_k: float,
    gamma: float,
    area_ratio: float,
    mach: float,
    t_wg_k: float,
) -> float:
    """Exact SI Bartz (1957) convective heat transfer coefficient h_g [W/(m^2*K)]."""
    m_term = 1.0 + 0.5 * (gamma - 1.0) * mach * mach
    sigma = 1.0 / (
        ((0.5 * (t_wg_k / tc_k) * m_term + 0.5) ** 0.68) * (m_term**0.12)
    )
    base = (
        (0.026 / (d_t**0.2))
        * ((mu_0**0.2) * cp_0 / (pr_0**0.6))
        * ((pc_pa / c_star) ** 0.8)
        * ((d_t / r_curv_throat) ** 0.1)
    )
    return base * ((1.0 / area_ratio) ** 0.9) * sigma


def gnielinski_coolant(
    mdot_per_ch: float,
    width_m: float,
    height_m: float,
    coolant: CoolantProps,
) -> tuple[float, float, float, float]:
    """Return (h_c [W/m^2-K], friction_factor, velocity [m/s], Re) via Gnielinski."""
    area = max(1e-8, width_m * height_m)
    perim = 2.0 * (width_m + height_m)
    dh = 4.0 * area / perim
    vel = mdot_per_ch / (coolant.density_kg_m3 * area)
    re = coolant.density_kg_m3 * vel * dh / coolant.viscosity_pa_s
    pr = coolant.prandtl

    # Petukhov smooth-pipe friction factor
    re_eff = max(3500.0, re)
    f_d = (0.79 * math.log(re_eff) - 1.64) ** (-2.0)
    if re >= 3000.0:
        nu = ((f_d / 8.0) * (re - 1000.0) * pr) / (
            1.0 + 12.7 * math.sqrt(f_d / 8.0) * (pr ** (2.0 / 3.0) - 1.0)
        )
    else:
        nu = 3.66
    h_c = nu * coolant.k_w_m_k / dh
    return h_c, f_d, vel, re


def solve_regen_cooling_1d(
    x_m: np.ndarray,
    r_m: np.ndarray,
    spec: Dict,
    alloy: Alloy,
    coolant: CoolantProps,
    geom: ChannelGeometry = ChannelGeometry(),
) -> AxialCoolingResult:
    """Counter-flow axial march (coolant enters at exit lip, leaves at injector)."""
    gas = spec["chamber_gas"]
    pc = float(spec["pc_pa"])
    tc = float(gas["tc_k"])
    gamma = float(gas["gamma"])
    cp_0 = float(gas["cp_j_kg_k"])
    mu_0 = float(gas["viscosity_pa_s"])
    pr_0 = float(gas["prandtl"])
    c_star = float(spec["performance"]["c_star_ideal_m_s"])
    mdot_fuel = float(spec["mass_flow"]["fuel_kg_s"])
    mdot_ch = mdot_fuel / geom.n_channels

    r_t = float(np.min(r_m))
    d_t = 2.0 * r_t
    r_curv = 0.5 * (1.5 + 0.382) * r_t
    i_throat = int(np.argmin(r_m))

    n = len(x_m)
    area_ratio = (r_m / r_t) ** 2
    mach = np.array(
        [_mach_from_ar(float(ar), gamma, supersonic=(i > i_throat)) for i, ar in enumerate(area_ratio)]
    )
    # Turbulent recovery factor r = Pr^(1/3)
    rec = pr_0 ** (1.0 / 3.0)
    m_term = 1.0 + 0.5 * (gamma - 1.0) * mach**2
    t_aw = tc * (1.0 + rec * 0.5 * (gamma - 1.0) * mach**2) / m_term

    q_flux = np.zeros(n)
    h_gas = np.zeros(n)
    h_cool = np.zeros(n)
    t_wg = np.zeros(n)
    t_wc = np.zeros(n)
    t_cool = np.zeros(n)
    p_cool = np.zeros(n)
    v_cool = np.zeros(n)

    t_c = coolant.inlet_temp_k
    p_c = coolant.inlet_pressure_pa
    q_wall_sum_w = 0.0

    # March BACKWARD from exit (n-1) to chamber inlet (0) = counter-flow!
    for i in range(n - 1, -1, -1):
        ri = float(r_m[i])
        # Local arc length ds along curved nozzle wall
        if i == n - 1:
            ds = math.hypot(float(x_m[i] - x_m[i - 1]), float(r_m[i] - r_m[i - 1]))
        else:
            ds = math.hypot(float(x_m[i + 1] - x_m[i]), float(r_m[i + 1] - r_m[i]))

        # Local channel width from circumference minus rib width
        circ = 2.0 * math.pi * (ri + geom.wall_thickness_m)
        pitch = circ / geom.n_channels
        w_ch = max(0.0008, pitch - geom.rib_thickness_m)
        h_ch = geom.channel_height_m

        h_c, f_d, vel_c, _ = gnielinski_coolant(mdot_ch, w_ch, h_ch, coolant)

        # Effective coolant-side area factor including rib fin efficiency!
        m_fin = math.sqrt(2.0 * h_c / (alloy.k_w_m_k * geom.rib_thickness_m))
        eta_fin = math.tanh(m_fin * h_ch) / (m_fin * h_ch) if m_fin * h_ch > 1e-6 else 1.0
        # Per pitch of inner hot-gas wall: base w_ch + two fin walls 2*h_ch*eta_fin
        area_enhance = (w_ch + 2.0 * h_ch * eta_fin) / pitch
        h_c_eff = h_c * area_enhance

        # Fixed-point iteration for Bartz sigma (depends on T_wg!)
        twg_guess = min(alloy.t_max_limit_k, 700.0)
        hg_val = 0.0
        twc_val = t_c
        q_val = 0.0
        for _ in range(15):
            hg_val = bartz_h_gas(
                d_t, r_curv, pc, c_star, mu_0, cp_0, pr_0, tc, gamma,
                float(area_ratio[i]), float(mach[i]), twg_guess,
            )
            r_tot = (1.0 / hg_val) + (geom.wall_thickness_m / alloy.k_w_m_k) + (1.0 / h_c_eff)
            q_val = (float(t_aw[i]) - t_c) / r_tot
            twg_new = float(t_aw[i]) - q_val / hg_val
            twc_val = t_c + q_val / h_c_eff
            if abs(twg_new - twg_guess) < 0.05:
                twg_guess = twg_new
                break
            twg_guess = 0.5 * twg_guess + 0.5 * twg_new

        # Record at station i
        q_flux[i] = q_val / 1.0e6
        h_gas[i] = hg_val
        h_cool[i] = h_c
        t_wg[i] = twg_guess
        t_wc[i] = twc_val
        t_cool[i] = t_c
        p_cool[i] = p_c / 1.0e5
        v_cool[i] = vel_c

        # Update coolant temperature & pressure drop over axial segment ds
        da_hot = 2.0 * math.pi * ri * ds
        dq_w = q_val * da_hot
        q_wall_sum_w += dq_w
        t_c += dq_w / (mdot_fuel * coolant.cp_j_kg_k)

        dh = 2.0 * w_ch * h_ch / (w_ch + h_ch)
        dp_pa = f_d * (ds / dh) * 0.5 * coolant.density_kg_m3 * vel_c * vel_c
        p_c -= dp_pa

    q_cool_gain_w = mdot_fuel * coolant.cp_j_kg_k * (t_c - coolant.inlet_temp_k)
    eb_err = abs(q_wall_sum_w - q_cool_gain_w) / max(q_wall_sum_w, 1.0) * 100.0
    i_peak_t = int(np.argmax(t_wg))

    return AxialCoolingResult(
        alloy=alloy,
        geom=geom,
        x_m=x_m,
        r_m=r_m,
        mach=mach,
        q_flux_mw_m2=q_flux,
        h_gas_w_m2k=h_gas,
        h_cool_w_m2k=h_cool,
        t_aw_k=t_aw,
        t_wall_hot_k=t_wg,
        t_wall_cold_k=t_wc,
        t_coolant_k=t_cool,
        p_coolant_bar=p_cool,
        velocity_coolant_m_s=v_cool,
        peak_heat_flux_mw_m2=float(np.max(q_flux)),
        peak_t_wall_hot_k=float(t_wg[i_peak_t]),
        peak_t_wall_x_mm=float(x_m[i_peak_t] * 1000.0),
        margin_to_limit_k=float(alloy.t_max_limit_k - np.max(t_wg)),
        coolant_delta_t_k=float(t_c - coolant.inlet_temp_k),
        coolant_delta_p_bar=float(coolant.inlet_pressure_pa / 1e5 - p_c / 1e5),
        energy_balance_error_pct=float(eb_err),
        q_total_kw=float(q_wall_sum_w / 1000.0),
    )
