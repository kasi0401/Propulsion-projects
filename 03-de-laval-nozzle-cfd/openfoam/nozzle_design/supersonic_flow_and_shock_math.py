"""Exact 1D isentropic, Prandtl-Meyer, normal shock, and flow-separation physics."""

from dataclasses import dataclass
import math
from typing import Optional

import numpy as np
from scipy.optimize import brentq


def area_mach_ratio(mach: float, gamma: float) -> float:
    """Isentropic area ratio A / A* for Mach number M."""
    g = gamma
    term = (2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * mach * mach)
    return (1.0 / mach) * (term ** ((g + 1.0) / (2.0 * (g - 1.0))))


def mach_from_area_ratio(
    area_ratio: float, gamma: float, supersonic: bool = True
) -> float:
    """Invert A / A* -> M on either the subsonic or supersonic branch."""
    if area_ratio < 1.0:
        if area_ratio > 1.0 - 1e-8:
            return 1.0
        raise ValueError(f"area_ratio must be >= 1.0, got {area_ratio}")
    if abs(area_ratio - 1.0) < 1e-9:
        return 1.0

    def resid(m: float) -> float:
        return area_mach_ratio(m, gamma) - area_ratio

    if supersonic:
        hi = 5.0
        while resid(hi) < 0.0:
            hi *= 2.0
        return float(brentq(resid, 1.0 + 1e-9, hi, xtol=1e-10))
    return float(brentq(resid, 1e-6, 1.0 - 1e-9, xtol=1e-10))


def prandtl_meyer(mach: float, gamma: float) -> float:
    """Prandtl-Meyer expansion angle nu(M) [radians]."""
    if mach <= 1.0:
        return 0.0
    g = gamma
    k = math.sqrt((g + 1.0) / (g - 1.0))
    b = math.sqrt(mach * mach - 1.0)
    return k * math.atan(b / k) - math.atan(b)


def mach_from_prandtl_meyer(nu_rad: float, gamma: float) -> float:
    """Invert Prandtl-Meyer angle nu(M) [radians] -> Mach number M >= 1."""
    if nu_rad <= 0.0:
        return 1.0

    def resid(m: float) -> float:
        return prandtl_meyer(m, gamma) - nu_rad

    hi = 5.0
    while resid(hi) < 0.0:
        hi *= 2.0
    return float(brentq(resid, 1.0, hi, xtol=1e-10))


@dataclass(frozen=True)
class NormalShockResult:
    m1: float
    m2: float
    p2_over_p1: float
    t2_over_t1: float
    rho2_over_rho1: float
    p02_over_p01: float


def normal_shock_relations(m1: float, gamma: float) -> NormalShockResult:
    """Exact Rankine-Hugoniot normal shock jump relations for upstream M1 >= 1."""
    if m1 < 1.0:
        raise ValueError(f"Normal shock requires M1 >= 1, got {m1}")
    g = gamma
    m1_sq = m1 * m1
    m2_sq = (1.0 + 0.5 * (g - 1.0) * m1_sq) / (g * m1_sq - 0.5 * (g - 1.0))
    m2 = math.sqrt(m2_sq)
    p2_p1 = 1.0 + (2.0 * g / (g + 1.0)) * (m1_sq - 1.0)
    rho2_rho1 = ((g + 1.0) * m1_sq) / (2.0 + (g - 1.0) * m1_sq)
    t2_t1 = p2_p1 / rho2_rho1

    # Total pressure ratio via isentropic relations on each side
    p01_p1 = (1.0 + 0.5 * (g - 1.0) * m1_sq) ** (g / (g - 1.0))
    p02_p2 = (1.0 + 0.5 * (g - 1.0) * m2_sq) ** (g / (g - 1.0))
    p02_p01 = p2_p1 * (p02_p2 / p01_p1)

    return NormalShockResult(
        m1=m1,
        m2=m2,
        p2_over_p1=p2_p1,
        t2_over_t1=t2_t1,
        rho2_over_rho1=rho2_rho1,
        p02_over_p01=p02_p01,
    )


def summerfield_separation_pressure(p_ambient_pa: float, ratio: float = 0.40) -> float:
    """Summerfield criterion: wall boundary layer separates when P_wall <= ~0.40 * P_a."""
    return ratio * p_ambient_pa


def yplus_first_cell_height(
    y_plus: float,
    rho: float,
    velocity: float,
    mu: float,
    char_length: float,
) -> float:
    """Estimate first-layer wall cell height delta_y [m] for target y+."""
    re = rho * velocity * char_length / mu
    cf = 0.058 * (re ** (-0.2))  # Turbulent flat-plate skin friction estimate
    tau_w = 0.5 * cf * rho * velocity * velocity
    u_tau = math.sqrt(tau_w / rho)
    return y_plus * mu / (rho * u_tau)


@dataclass(frozen=True)
class FlowRegimeResult:
    name: str
    p_ambient_pa: float
    npr: float
    p_exit_isentropic_pa: float
    m_exit_isentropic: float
    x_m: np.ndarray
    area_ratio: np.ndarray
    mach: np.ndarray
    pressure_pa: np.ndarray
    temperature_k: np.ndarray
    has_internal_normal_shock: bool
    shock_x_m: Optional[float]
    shock_m1: Optional[float]
    shock_m2: Optional[float]
    summerfield_sep_x_m: Optional[float]
    thrust_1d_n: float


def solve_flow_regime(
    name: str,
    x_m: np.ndarray,
    r_m: np.ndarray,
    pc_pa: float,
    tc_k: float,
    p_ambient_pa: float,
    gamma: float,
    r_specific: float,
) -> FlowRegimeResult:
    """Compute exact 1D axial distribution including normal shock & Summerfield check."""
    g = gamma
    r_t = float(np.min(r_m))
    i_throat = int(np.argmin(r_m))
    area_ratio = (r_m / r_t) ** 2
    a_t = math.pi * r_t * r_t
    a_e = math.pi * float(r_m[-1]) ** 2
    eps_exit = a_e / a_t

    m_isen = np.array(
        [
            mach_from_area_ratio(float(ar), g, supersonic=(i > i_throat))
            for i, ar in enumerate(area_ratio)
        ],
        dtype=float,
    )
    p_isen = pc_pa * (1.0 + 0.5 * (g - 1.0) * m_isen**2) ** (-g / (g - 1.0))
    t_isen = tc_k / (1.0 + 0.5 * (g - 1.0) * m_isen**2)

    m_e_isen = float(m_isen[-1])
    p_e_isen = float(p_isen[-1])
    # Pressure at exit immediately after a hypothetical normal shock standing at the exit lip
    ns_exit = normal_shock_relations(m_e_isen, g)
    p_e_normal_shock = p_e_isen * ns_exit.p2_over_p1

    has_shock = False
    shock_x: Optional[float] = None
    shock_m1: Optional[float] = None
    shock_m2: Optional[float] = None

    mach = m_isen.copy()
    pressure = p_isen.copy()
    temperature = t_isen.copy()

    # Check if back pressure is high enough to push a normal shock inside the diverging section
    if p_e_normal_shock < p_ambient_pa < pc_pa:
        # Check whether nozzle stays choked at all (subsonic venturi threshold)
        m_sub_exit = mach_from_area_ratio(eps_exit, g, supersonic=False)
        p_sub_exit = pc_pa * (1.0 + 0.5 * (g - 1.0) * m_sub_exit**2) ** (-g / (g - 1.0))
        if p_ambient_pa < p_sub_exit:
            has_shock = True

            def _exit_p_given_shock_ar(ar_s: float) -> float:
                m1 = mach_from_area_ratio(ar_s, g, supersonic=True)
                ns = normal_shock_relations(m1, g)
                p02 = pc_pa * ns.p02_over_p01
                a_star2 = a_t / ns.p02_over_p01
                m_e_sub = mach_from_area_ratio(a_e / a_star2, g, supersonic=False)
                p_e_sub = p02 * (1.0 + 0.5 * (g - 1.0) * m_e_sub**2) ** (-g / (g - 1.0))
                return p_e_sub - p_ambient_pa

            ar_lo = 1.0 + 1e-4
            ar_hi = eps_exit - 1e-4
            f_lo = _exit_p_given_shock_ar(ar_lo)
            f_hi = _exit_p_given_shock_ar(ar_hi)
            if f_lo * f_hi <= 0.0:
                ar_shock = float(brentq(_exit_p_given_shock_ar, ar_lo, ar_hi, xtol=1e-6))
                # Locate first diverging index >= ar_shock
                div_x = x_m[i_throat:]
                div_ar = area_ratio[i_throat:]
                i_rel = int(np.searchsorted(div_ar, ar_shock))
                i_s = min(len(x_m) - 1, i_throat + i_rel)
                shock_x = float(x_m[i_s])

                m1 = mach_from_area_ratio(ar_shock, g, supersonic=True)
                ns = normal_shock_relations(m1, g)
                shock_m1 = m1
                shock_m2 = ns.m2

                p02 = pc_pa * ns.p02_over_p01
                a_star2 = a_t / ns.p02_over_p01
                for k in range(i_s, len(x_m)):
                    ar_k = (math.pi * float(r_m[k]) ** 2) / a_star2
                    mk = mach_from_area_ratio(max(1.0, ar_k), g, supersonic=False)
                    mach[k] = mk
                    pressure[k] = p02 * (1.0 + 0.5 * (g - 1.0) * mk**2) ** (-g / (g - 1.0))
                    temperature[k] = tc_k / (1.0 + 0.5 * (g - 1.0) * mk**2)

    # Summerfield separation check (along isentropic supersonic wall pressure)
    p_sep = summerfield_separation_pressure(p_ambient_pa, ratio=0.40)
    sep_x: Optional[float] = None
    for k in range(i_throat + 1, len(x_m)):
        if p_isen[k] <= p_sep:
            sep_x = float(x_m[k])
            break

    # 1D exit thrust (mass flux * V_e + (P_e - P_a) * A_e)
    m_e = float(mach[-1])
    p_e = float(pressure[-1])
    t_e = float(temperature[-1])
    v_e = m_e * math.sqrt(g * r_specific * t_e)
    rho_e = p_e / (r_specific * t_e)
    thrust = rho_e * v_e * a_e * v_e + (p_e - p_ambient_pa) * a_e

    return FlowRegimeResult(
        name=name,
        p_ambient_pa=p_ambient_pa,
        npr=pc_pa / p_ambient_pa,
        p_exit_isentropic_pa=p_e_isen,
        m_exit_isentropic=m_e_isen,
        x_m=x_m,
        area_ratio=area_ratio,
        mach=mach,
        pressure_pa=pressure,
        temperature_k=temperature,
        has_internal_normal_shock=has_shock,
        shock_x_m=shock_x,
        shock_m1=shock_m1,
        shock_m2=shock_m2,
        summerfield_sep_x_m=sep_x,
        thrust_1d_n=thrust,
    )
