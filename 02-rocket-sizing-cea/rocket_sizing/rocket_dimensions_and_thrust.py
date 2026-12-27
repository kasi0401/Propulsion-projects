"""1D rocket nozzle performance and thrust chamber sizing."""

from dataclasses import dataclass
import math
from typing import Dict

from .combustion_chemistry_solver import (
    EquilibriumResult,
    solve_chamber_equilibrium,
    solve_isentropic_expansion,
)
from .rocket_fuel_ingredients import PropellantPair

G0 = 9.80665  # m/s^2


@dataclass(frozen=True)
class NozzlePerformance:
    of_ratio: float
    pc_pa: float
    p_ambient_pa: float
    chamber_tc_k: float
    molar_mass_kg_mol: float
    gamma_frozen: float
    c_star_m_s: float
    cf_frozen: float
    cf_shifting: float
    isp_sl_frozen_s: float
    isp_sl_shifting_s: float
    isp_vac_frozen_s: float
    expansion_ratio_opt: float  # A_e / A_t for P_e = P_a (frozen ideal)
    bulk_density_kg_m3: float
    density_isp_s_kg_m3: float
    chamber_eq: EquilibriumResult
    exit_eq_shifting: EquilibriumResult


@dataclass(frozen=True)
class ChamberSizing:
    thrust_n: float
    pc_pa: float
    p_ambient_pa: float
    of_ratio: float
    eta_cstar: float
    eta_cf: float
    mdot_total_kg_s: float
    mdot_ox_kg_s: float
    mdot_fuel_kg_s: float
    isp_delivered_s: float
    c_star_delivered_m_s: float
    cf_delivered: float
    throat_area_m2: float
    throat_diameter_m: float
    exit_area_m2: float
    exit_diameter_m: float
    expansion_ratio: float
    contraction_ratio: float
    chamber_area_m2: float
    chamber_diameter_m: float
    l_star_m: float
    chamber_volume_m3: float
    chamber_length_m: float


def _gamma_function(gamma: float) -> float:
    """Vandenkerckhove function Gamma(gamma)."""
    return math.sqrt(gamma) * ((2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0))))


def _ideal_expansion_ratio(gamma: float, pr_exit_over_chamber: float) -> float:
    """A_e / A_t for isentropic expansion to P_e / P_c."""
    g = gamma
    big_gamma = _gamma_function(g)
    pr = pr_exit_over_chamber
    denom = math.sqrt(
        (2.0 * g / (g - 1.0)) * (pr ** (2.0 / g)) * (1.0 - pr ** ((g - 1.0) / g))
    )
    return big_gamma / denom


def compute_nozzle_performance(
    pair: PropellantPair,
    of_ratio: float,
    pc_pa: float,
    p_ambient_pa: float = 101325.0,
) -> NozzlePerformance:
    """Evaluate chamber equilibrium plus frozen & shifting nozzle performance."""
    eq_c = solve_chamber_equilibrium(pair, of_ratio, pc_pa)
    eq_e = solve_isentropic_expansion(pair, of_ratio, eq_c, p_ambient_pa)

    g = eq_c.gamma_frozen
    r_spec = eq_c.r_specific_j_kg_k
    t_c = eq_c.temperature_k
    big_gamma = _gamma_function(g)

    # Characteristic velocity c* (frozen ideal throat)
    c_star = math.sqrt(r_spec * t_c) / big_gamma

    # Frozen ideal thrust coefficient (optimally expanded to p_ambient_pa)
    pr = p_ambient_pa / pc_pa
    cf_frozen = big_gamma * math.sqrt(
        (2.0 * g / (g - 1.0)) * (1.0 - pr ** ((g - 1.0) / g))
    )
    eps_opt = _ideal_expansion_ratio(g, pr)
    isp_sl_frozen = c_star * cf_frozen / G0
    # Vacuum Isp at same optimum sea-level area ratio: adds (P_a / P_c) * eps
    cf_vac = cf_frozen + pr * eps_opt
    isp_vac_frozen = c_star * cf_vac / G0

    # Shifting-equilibrium exit velocity and Isp (exact enthalpy drop)
    dh_shift = max(0.0, eq_c.enthalpy_j_kg - eq_e.enthalpy_j_kg)
    v_e_shift = math.sqrt(2.0 * dh_shift)
    isp_sl_shift = v_e_shift / G0
    cf_shift = v_e_shift / c_star

    # Bulk propellant density: (1 + O/F) / (1/rho_f + O/F/rho_ox)
    rho_bulk = (1.0 + of_ratio) / (
        1.0 / pair.fuel.density_kg_m3 + of_ratio / pair.oxidizer.density_kg_m3
    )

    return NozzlePerformance(
        of_ratio=of_ratio,
        pc_pa=pc_pa,
        p_ambient_pa=p_ambient_pa,
        chamber_tc_k=t_c,
        molar_mass_kg_mol=eq_c.molar_mass_kg_mol,
        gamma_frozen=g,
        c_star_m_s=c_star,
        cf_frozen=cf_frozen,
        cf_shifting=cf_shift,
        isp_sl_frozen_s=isp_sl_frozen,
        isp_sl_shifting_s=isp_sl_shift,
        isp_vac_frozen_s=isp_vac_frozen,
        expansion_ratio_opt=eps_opt,
        bulk_density_kg_m3=rho_bulk,
        density_isp_s_kg_m3=rho_bulk * isp_sl_shift,
        chamber_eq=eq_c,
        exit_eq_shifting=eq_e,
    )


def estimate_transport_properties(eq: EquilibriumResult) -> Dict[str, float]:
    """Estimate hot-gas dynamic viscosity, Prandtl number, and conductivity.

    Uses standard Sutherland-like scaling for high-temperature hydrocarbon/water
    combustion products and Eucken's relation for Prandtl number (ready for
    Bartz correlation in Project 4 and CFD initialization in Project 3).
    """
    t = eq.temperature_k
    g = eq.gamma_frozen
    cp = eq.cp_j_kg_k
    # Bartz (1957) viscosity correlation converted cleanly to SI [Pa*s]:
    # mu [lb/(in*s)] = 46.6e-10 * M[g/mol]^0.5 * T[R]^0.6
    # => mu [Pa*s]   = 1.184e-7 * M[g/mol]^0.5 * T[K]^0.6
    mu = 1.184e-7 * (eq.molar_mass_kg_mol * 1000.0) ** 0.5 * (t**0.6)
    pr = 4.0 * g / (9.0 * g - 5.0)  # Eucken approximation
    k_w_m_k = mu * cp / pr
    return {
        "viscosity_pa_s": mu,
        "prandtl": pr,
        "thermal_conductivity_w_m_k": k_w_m_k,
    }


def size_thrust_chamber(
    perf: NozzlePerformance,
    thrust_n: float,
    l_star_m: float,
    contraction_ratio: float = 4.0,
    eta_cstar: float = 0.96,
    eta_cf: float = 0.97,
) -> ChamberSizing:
    """Size throat, exit, and combustion chamber geometry for a target thrust."""
    c_star_del = eta_cstar * perf.c_star_m_s
    cf_del = eta_cf * perf.cf_shifting
    isp_del = c_star_del * cf_del / G0

    mdot_tot = thrust_n / (isp_del * G0)
    mdot_fuel = mdot_tot / (1.0 + perf.of_ratio)
    mdot_ox = mdot_tot - mdot_fuel

    a_t = mdot_tot * c_star_del / perf.pc_pa
    d_t = math.sqrt(4.0 * a_t / math.pi)
    eps = perf.expansion_ratio_opt
    a_e = a_t * eps
    d_e = math.sqrt(4.0 * a_e / math.pi)

    a_c = a_t * contraction_ratio
    d_c = math.sqrt(4.0 * a_c / math.pi)
    v_c = l_star_m * a_t
    # Cylindrical chamber length (excluding small converging volume allowance)
    l_c = v_c / a_c

    return ChamberSizing(
        thrust_n=thrust_n,
        pc_pa=perf.pc_pa,
        p_ambient_pa=perf.p_ambient_pa,
        of_ratio=perf.of_ratio,
        eta_cstar=eta_cstar,
        eta_cf=eta_cf,
        mdot_total_kg_s=mdot_tot,
        mdot_ox_kg_s=mdot_ox,
        mdot_fuel_kg_s=mdot_fuel,
        isp_delivered_s=isp_del,
        c_star_delivered_m_s=c_star_del,
        cf_delivered=cf_del,
        throat_area_m2=a_t,
        throat_diameter_m=d_t,
        exit_area_m2=a_e,
        exit_diameter_m=d_e,
        expansion_ratio=eps,
        contraction_ratio=contraction_ratio,
        chamber_area_m2=a_c,
        chamber_diameter_m=d_c,
        l_star_m=l_star_m,
        chamber_volume_m3=v_c,
        chamber_length_m=l_c,
    )
