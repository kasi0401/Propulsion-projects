"""Gordon-McBride Gibbs free energy minimization equilibrium solver (C-H-O).

Also provides an optional live ``rocketcea`` backend adapter when installed
(e.g., on Linux/WSL2) for direct NASA CEA parity verification.
"""

from dataclasses import dataclass
import importlib.util
import math
from typing import Dict, Optional, Tuple

import numpy as np
from scipy.optimize import brentq

from .rocket_fuel_ingredients import PropellantPair
from .hot_exhaust_gas_data import P_STD_PA, R_UNIVERSAL, SPECIES_LIST

_SPECIES_NAMES = tuple(s.name for s in SPECIES_LIST)
_MOLAR_MASSES = np.array([s.molar_mass_kg_mol for s in SPECIES_LIST], dtype=float)
_A_MAT = np.array(
    [[s.atoms_c, s.atoms_h, s.atoms_o] for s in SPECIES_LIST], dtype=float
).T  # shape (3, 8)


@dataclass(frozen=True)
class EquilibriumResult:
    temperature_k: float
    pressure_pa: float
    molar_mass_kg_mol: float  # Average molecular weight [kg/mol]
    cp_j_kg_k: float  # Frozen mixture Cp [J/(kg*K)]
    gamma_frozen: float  # Frozen specific heat ratio
    r_specific_j_kg_k: float  # R_u / M [J/(kg*K)]
    enthalpy_j_kg: float  # Mixture specific enthalpy [J/kg]
    entropy_j_kg_k: float  # Mixture specific entropy [J/(kg*K)]
    mole_fractions: Dict[str, float]
    total_moles_per_kg: float


def available_backend() -> str:
    """Return 'rocketcea' if live NASA CEA wrapper is installed, else 'gibbs-py'."""
    return "rocketcea" if importlib.util.find_spec("rocketcea") is not None else "gibbs-py"


def _mixture_elements_and_enthalpy(
    pair: PropellantPair, of_ratio: float
) -> Tuple[np.ndarray, float]:
    """Return element moles [C, H, O] and total enthalpy [J] per 1 kg of propellants."""
    m_fuel = 1.0 / (1.0 + of_ratio)
    m_ox = of_ratio / (1.0 + of_ratio)

    n_fuel = m_fuel / pair.fuel.molar_mass_kg_mol
    n_ox = m_ox / pair.oxidizer.molar_mass_kg_mol

    b = np.array(
        [
            n_fuel * pair.fuel.atoms_c + n_ox * pair.oxidizer.atoms_c,
            n_fuel * pair.fuel.atoms_h + n_ox * pair.oxidizer.atoms_h,
            n_fuel * pair.fuel.atoms_o + n_ox * pair.oxidizer.atoms_o,
        ],
        dtype=float,
    )
    h_in = n_fuel * pair.fuel.enthalpy_f_j_mol + n_ox * pair.oxidizer.enthalpy_f_j_mol
    return b, h_in


def solve_tp_equilibrium(
    t_k: float,
    pressure_pa: float,
    b_per_kg: np.ndarray,
    lam_init: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, EquilibriumResult]:
    """Minimize Gibbs free energy at fixed (T, P) and element vector b [mol/kg].

    Uses damped Newton-Raphson on the dual Lagrange multipliers (Gordon-McBride).
    Returns (n_moles_per_kg, lambda_solution, EquilibriumResult).
    """
    active_elem = np.where(b_per_kg > 1e-12)[0]
    active_spec = np.where(
        np.all(_A_MAT[np.setdiff1d([0, 1, 2], active_elem)] == 0.0, axis=0)
    )[0]

    a_sub = _A_MAT[np.ix_(active_elem, active_spec)]  # (ne, ns)
    b_sub = b_per_kg[active_elem]
    ne, ns = a_sub.shape

    g0_rt = np.array(
        [SPECIES_LIST[i].gibbs_std_over_rt(t_k) for i in active_spec], dtype=float
    )
    ln_p = math.log(pressure_pa / P_STD_PA)
    mu0 = g0_rt + ln_p

    # Normalize element balance so optimization variables are O(1)
    b_scale = float(np.sum(b_sub))
    b_norm = b_sub / b_scale

    # Feasible strictly positive initial guess (fallback uniform positive if needed)
    if lam_init is not None and len(lam_init) == ns and np.all(lam_init > 0.0):
        n0 = lam_init / b_scale
    else:
        n0 = np.full(ns, 0.25 / ns, dtype=float)
        # Seed major species stoichiometrically for instant convergence
        name_to_idx = {SPECIES_LIST[i].name: k for k, i in enumerate(active_spec)}
        if "CO" in name_to_idx and "C" in ("C",):
            c_idx = int(np.where(active_elem == 0)[0][0]) if 0 in active_elem else -1
            if c_idx >= 0:
                n0[name_to_idx["CO"]] = max(1e-4, b_norm[c_idx])
        if "H2O" in name_to_idx and 1 in active_elem:
            h_idx = int(np.where(active_elem == 1)[0][0])
            n0[name_to_idx["H2O"]] = max(1e-4, 0.4 * b_norm[h_idx])
        if "H2" in name_to_idx and 1 in active_elem:
            h_idx = int(np.where(active_elem == 1)[0][0])
            n0[name_to_idx["H2"]] = max(1e-4, 0.1 * b_norm[h_idx])

    from scipy.optimize import minimize

    n_floor = 1e-18

    def _gibbs_and_grad(n_v: np.ndarray):
        n_pos = np.maximum(n_v, n_floor)
        n_tot = float(np.sum(n_pos))
        ln_x = np.log(n_pos / n_tot)
        mu = mu0 + ln_x
        g_val = float(np.dot(n_pos, mu))
        return g_val, mu

    constraints = {
        "type": "eq",
        "fun": lambda n_v: a_sub @ n_v - b_norm,
        "jac": lambda _n_v: a_sub,
    }
    bounds = [(n_floor, float(np.max(b_norm)) * 1.5) for _ in range(ns)]

    res_opt = minimize(
        _gibbs_and_grad,
        n0,
        jac=True,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-13, "maxiter": 250},
    )
    n_sub = np.maximum(res_opt.x, 0.0) * b_scale
    lam = n_sub.copy()

    n_full = np.zeros(len(SPECIES_LIST), dtype=float)
    n_full[active_spec] = n_sub
    n_total = float(np.sum(n_full))
    x = n_full / n_total

    m_avg = float(np.dot(x, _MOLAR_MASSES))
    cp_mol = 0.0
    h_kg = 0.0
    s_kg = 0.0
    for i, sp in enumerate(SPECIES_LIST):
        if n_full[i] <= 0.0:
            continue
        cp_i, h_i, s0_i = sp.properties(t_k)
        cp_mol += x[i] * cp_i
        h_kg += n_full[i] * h_i
        if x[i] > 1e-30:
            s_kg += n_full[i] * (s0_i - R_UNIVERSAL * (math.log(x[i]) + ln_p))

    cp_kg = cp_mol / m_avg
    r_spec = R_UNIVERSAL / m_avg
    gamma_f = cp_kg / (cp_kg - r_spec)
    mole_fracs = {name: float(x[i]) for i, name in enumerate(_SPECIES_NAMES)}

    return (
        n_full,
        lam,
        EquilibriumResult(
            temperature_k=float(t_k),
            pressure_pa=float(pressure_pa),
            molar_mass_kg_mol=m_avg,
            cp_j_kg_k=cp_kg,
            gamma_frozen=gamma_f,
            r_specific_j_kg_k=r_spec,
            enthalpy_j_kg=h_kg,
            entropy_j_kg_k=s_kg,
            mole_fractions=mole_fracs,
            total_moles_per_kg=n_total,
        ),
    )


def solve_chamber_equilibrium(
    pair: PropellantPair, of_ratio: float, pc_pa: float
) -> EquilibriumResult:
    """Solve adiabatic constant-pressure combustion equilibrium (H, P) in chamber."""
    b, h_target = _mixture_elements_and_enthalpy(pair, of_ratio)
    lam_cache: Dict[str, Optional[np.ndarray]] = {"lam": None}

    def enthalpy_residual(t_k: float) -> float:
        _, lam, eq = solve_tp_equilibrium(t_k, pc_pa, b, lam_cache["lam"])
        lam_cache["lam"] = lam
        return eq.enthalpy_j_kg - h_target

    t_low, t_high = 900.0, 4600.0
    t_c = brentq(enthalpy_residual, t_low, t_high, xtol=1e-2, maxiter=80)
    _, _, eq_c = solve_tp_equilibrium(t_c, pc_pa, b, lam_cache["lam"])
    return eq_c


def solve_isentropic_expansion(
    pair: PropellantPair,
    of_ratio: float,
    chamber_eq: EquilibriumResult,
    p_exit_pa: float,
) -> EquilibriumResult:
    """Solve shifting-equilibrium isentropic expansion to exit pressure P_e."""
    b, _ = _mixture_elements_and_enthalpy(pair, of_ratio)
    s_target = chamber_eq.entropy_j_kg_k
    lam_cache: Dict[str, Optional[np.ndarray]] = {"lam": None}

    def entropy_residual(t_k: float) -> float:
        _, lam, eq = solve_tp_equilibrium(t_k, p_exit_pa, b, lam_cache["lam"])
        lam_cache["lam"] = lam
        return eq.entropy_j_kg_k - s_target

    t_hi = chamber_eq.temperature_k
    t_lo = 600.0
    f_lo = entropy_residual(t_lo)
    if f_lo > 0.0:
        t_lo = 350.0
    t_e = brentq(entropy_residual, t_lo, t_hi, xtol=1e-2, maxiter=80)
    _, _, eq_e = solve_tp_equilibrium(t_e, p_exit_pa, b, lam_cache["lam"])
    return eq_e


def rocketcea_compare(
    ox_name: str,
    fuel_name: str,
    pc_bar: float,
    of_ratio: float,
    p_exit_bar: float = 1.01325,
) -> Optional[Dict[str, float]]:
    """Run live RocketCEA comparison if installed; returns None otherwise."""
    if available_backend() != "rocketcea":
        return None
    from rocketcea.cea_obj import CEA_Obj  # type: ignore

    cea = CEA_Obj(oxName=ox_name, fuelName=fuel_name)
    pc_psi = pc_bar * 14.5037738
    eps = cea.get_eps_at_PcOvPe(Pc=pc_psi, MR=of_ratio, PcOvPe=pc_bar / p_exit_bar)
    cstar_ft_s = cea.get_Cstar(Pc=pc_psi, MR=of_ratio)
    tc_r = cea.get_Tcomb(Pc=pc_psi, MR=of_ratio)
    isp_sl = cea.estimate_Ambient_Isp(
        Pc=pc_psi, MR=of_ratio, eps=eps, Pamb=p_exit_bar * 14.5037738
    )[0]
    isp_vac = cea.get_Isp(Pc=pc_psi, MR=of_ratio, eps=eps)
    return {
        "tc_k": tc_r * 5.0 / 9.0,
        "cstar_m_s": cstar_ft_s * 0.3048,
        "isp_sl_s": float(isp_sl),
        "isp_vac_s": float(isp_vac),
        "eps": float(eps),
    }
