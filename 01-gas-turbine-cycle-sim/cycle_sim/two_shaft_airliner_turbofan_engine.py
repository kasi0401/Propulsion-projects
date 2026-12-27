"""Two-spool separate-exhaust turbofan cycle simulator."""

from dataclasses import dataclass, replace
import math
from typing import Dict, Optional, Tuple

import numpy as np

from .sky_temperature_and_pressure import isa_atmosphere
from .air_math_and_nozzle_speed import (
    COLD_AIR,
    HOT_GAS,
    GasModel,
    NozzleResult,
    NozzleType,
    mil_e_5008b_inlet_recovery,
    solve_nozzle,
    stagnation_pressure,
    stagnation_temperature,
)


@dataclass(frozen=True)
class TurbofanConfig:
    mach: float
    altitude_m: float
    bypass_ratio: float  # alpha = m_dot_bypass / m_dot_core
    fpr: float  # Fan pressure ratio pi_f
    opr: float  # Overall pressure ratio pi_f * pi_hpc
    tit_k: float  # Turbine inlet temperature T04 [K]
    qr_j_kg: float = 43.0e6  # Lower heating value (Jet-A) [J/kg]
    # Component efficiencies & pressure recovery factors
    eta_f: float = 0.89
    eta_c: float = 0.88  # HPC adiabatic efficiency
    eta_t_h: float = 0.90  # HPT adiabatic efficiency
    eta_t_l: float = 0.91  # LPT adiabatic efficiency
    eta_b: float = 0.99
    eta_m_h: float = 0.99
    eta_m_l: float = 0.99
    pi_d: Optional[float] = None
    pi_b: float = 0.95
    pi_n_core: float = 0.985
    pi_n_bypass: float = 0.985
    eta_n: float = 1.0
    # Gas models
    cold_gas: GasModel = COLD_AIR
    hot_gas: GasModel = HOT_GAS
    nozzle_type: NozzleType = "converging"


@dataclass(frozen=True)
class TurbofanResult:
    config: TurbofanConfig
    feasible: bool
    reason: str
    specific_thrust_n_s_kg: float  # Per unit TOTAL inlet mass flow (core + bypass)
    core_thrust_fraction: float
    bypass_thrust_fraction: float
    tsfc_kg_n_s: float
    fuel_to_air_core: float
    v0_m_s: float
    core_nozzle: Optional[NozzleResult]
    bypass_nozzle: Optional[NozzleResult]
    velocity_ratio: float  # V19 / V9
    eta_thermal: float
    eta_propulsive: float
    eta_overall: float
    stations: Dict[str, Tuple[float, float]]  # label -> (T0 [K], P0 [Pa])

    @property
    def tsfc_g_kn_s(self) -> float:
        return self.tsfc_kg_n_s * 1.0e6

    @property
    def tsfc_mg_n_s(self) -> float:
        return self.tsfc_kg_n_s * 1.0e6


def _infeasible(cfg: TurbofanConfig, reason: str, v0: float = 0.0) -> TurbofanResult:
    return TurbofanResult(
        config=cfg,
        feasible=False,
        reason=reason,
        specific_thrust_n_s_kg=math.nan,
        core_thrust_fraction=math.nan,
        bypass_thrust_fraction=math.nan,
        tsfc_kg_n_s=math.nan,
        fuel_to_air_core=math.nan,
        v0_m_s=v0,
        core_nozzle=None,
        bypass_nozzle=None,
        velocity_ratio=math.nan,
        eta_thermal=math.nan,
        eta_propulsive=math.nan,
        eta_overall=math.nan,
        stations={},
    )


def run_turbofan(cfg: TurbofanConfig) -> TurbofanResult:
    """Solve 1D station-by-station cycle for a two-spool separate-exhaust turbofan."""
    if cfg.bypass_ratio < 0.0:
        return _infeasible(cfg, "Bypass ratio must be >= 0")
    if cfg.fpr <= 1.0:
        return _infeasible(cfg, "FPR must be > 1.0")
    if cfg.opr <= cfg.fpr:
        return _infeasible(cfg, f"OPR ({cfg.opr}) must exceed FPR ({cfg.fpr})")

    atm = isa_atmosphere(cfg.altitude_m, gamma=cfg.cold_gas.gamma)
    t_a = atm.temperature_k
    p_a = atm.pressure_pa
    gc = cfg.cold_gas
    gt = cfg.hot_gas
    exp_c = (gc.gamma - 1.0) / gc.gamma
    exp_t = (gt.gamma - 1.0) / gt.gamma

    a_0 = math.sqrt(gc.gamma * gc.R * t_a)
    v_0 = cfg.mach * a_0
    alpha = cfg.bypass_ratio

    # Station 0 -> 2: Diffuser
    t00 = stagnation_temperature(t_a, cfg.mach, gc.gamma)
    p00 = stagnation_pressure(p_a, cfg.mach, gc.gamma)
    pi_d = cfg.pi_d
    if pi_d is None:
        pi_d = 0.98 * mil_e_5008b_inlet_recovery(cfg.mach)
    t02 = t00
    p02 = pi_d * p00

    # Station 2 -> 13: Fan (processes core + bypass)
    p013 = cfg.fpr * p02
    t013 = t02 * (1.0 + (cfg.fpr**exp_c - 1.0) / cfg.eta_f)
    w_fan_per_core = (1.0 + alpha) * gc.cp * (t013 - t02)

    # Station 13 -> 3: High-Pressure Compressor (core only)
    pi_hpc = cfg.opr / cfg.fpr
    p03 = pi_hpc * p013
    t03 = t013 * (1.0 + (pi_hpc**exp_c - 1.0) / cfg.eta_c)
    w_hpc_per_core = gc.cp * (t03 - t013)

    # Station 3 -> 4: Combustor
    t04 = cfg.tit_k
    if t04 <= t03:
        return _infeasible(cfg, f"TIT ({t04:.1f} K) <= T03 ({t03:.1f} K)", v_0)
    p04 = cfg.pi_b * p03
    denom = cfg.eta_b * cfg.qr_j_kg - gt.cp * t04
    if denom <= 0.0:
        return _infeasible(cfg, "TIT exceeds adiabatic energy ceiling", v_0)
    f = (gt.cp * t04 - gc.cp * t03) / denom
    if f <= 0.0:
        return _infeasible(cfg, "Computed fuel-to-air ratio <= 0", v_0)

    # Station 4 -> 45: HPT drives HPC
    t045 = t04 - w_hpc_per_core / (cfg.eta_m_h * (1.0 + f) * gt.cp)
    if t045 <= 0.0:
        return _infeasible(cfg, "HPT exit temperature <= 0 K", v_0)
    base_h = 1.0 - (1.0 / cfg.eta_t_h) * (1.0 - t045 / t04)
    if base_h <= 0.0:
        return _infeasible(cfg, "HPT cannot supply required HPC work", v_0)
    p045 = p04 * (base_h ** (1.0 / exp_t))

    # Station 45 -> 5: LPT drives Fan
    t05 = t045 - w_fan_per_core / (cfg.eta_m_l * (1.0 + f) * gt.cp)
    if t05 <= 0.0:
        return _infeasible(cfg, "LPT exit temperature <= 0 K", v_0)
    base_l = 1.0 - (1.0 / cfg.eta_t_l) * (1.0 - t05 / t045)
    if base_l <= 0.0:
        return _infeasible(cfg, "LPT cannot supply required Fan work", v_0)
    p05 = p045 * (base_l ** (1.0 / exp_t))

    if p05 * cfg.pi_n_core <= p_a:
        return _infeasible(cfg, "Core nozzle total pressure <= ambient", v_0)
    if p013 * cfg.pi_n_bypass <= p_a:
        return _infeasible(cfg, "Bypass nozzle total pressure <= ambient", v_0)

    core_noz = solve_nozzle(
        t0_in=t05,
        p0_in=p05,
        p_ambient=p_a,
        gas=gt,
        pi_n=cfg.pi_n_core,
        eta_n=cfg.eta_n,
        nozzle_type=cfg.nozzle_type,
    )
    bypass_noz = solve_nozzle(
        t0_in=t013,
        p0_in=p013,
        p_ambient=p_a,
        gas=gc,
        pi_n=cfg.pi_n_bypass,
        eta_n=cfg.eta_n,
        nozzle_type=cfg.nozzle_type,
    )

    f_core_per_mc = (1.0 + f) * core_noz.specific_gross_thrust_n_s_kg - v_0
    f_byp_per_mc = alpha * (bypass_noz.specific_gross_thrust_n_s_kg - v_0)
    f_tot_per_mc = f_core_per_mc + f_byp_per_mc
    if f_tot_per_mc <= 0.0:
        return _infeasible(cfg, "Net specific thrust <= 0", v_0)

    f_spec = f_tot_per_mc / (1.0 + alpha)
    tsfc = f / f_tot_per_mc

    # Efficiencies (per unit core mass flow)
    v9_eff = core_noz.specific_gross_thrust_n_s_kg
    v19_eff = bypass_noz.specific_gross_thrust_n_s_kg
    delta_ke = 0.5 * (
        (1.0 + f) * v9_eff**2 + alpha * v19_eff**2 - (1.0 + alpha) * v_0**2
    )
    q_in = f * cfg.qr_j_kg
    eta_th = delta_ke / q_in if q_in > 0.0 else math.nan
    eta_p = (f_tot_per_mc * v_0) / delta_ke if (delta_ke > 0.0 and v_0 > 0.0) else 0.0
    eta_o = (f_tot_per_mc * v_0) / q_in if (q_in > 0.0 and v_0 > 0.0) else 0.0

    stations: Dict[str, Tuple[float, float]] = {
        "0": (t00, p00),
        "2": (t02, p02),
        "13": (t013, p013),
        "3": (t03, p03),
        "4": (t04, p04),
        "45": (t045, p045),
        "5": (t05, p05),
        "9": (t05, cfg.pi_n_core * p05),
        "19": (t013, cfg.pi_n_bypass * p013),
    }

    return TurbofanResult(
        config=cfg,
        feasible=True,
        reason="OK",
        specific_thrust_n_s_kg=f_spec,
        core_thrust_fraction=f_core_per_mc / f_tot_per_mc,
        bypass_thrust_fraction=f_byp_per_mc / f_tot_per_mc,
        tsfc_kg_n_s=tsfc,
        fuel_to_air_core=f,
        v0_m_s=v_0,
        core_nozzle=core_noz,
        bypass_nozzle=bypass_noz,
        velocity_ratio=bypass_noz.exit_velocity_m_s / core_noz.exit_velocity_m_s
        if core_noz.exit_velocity_m_s > 0.0
        else math.nan,
        eta_thermal=eta_th,
        eta_propulsive=eta_p,
        eta_overall=eta_o,
        stations=stations,
    )


def find_optimal_fpr(
    base_cfg: TurbofanConfig,
    fpr_min: float = 1.15,
    fpr_max: float = 4.5,
    samples: int = 160,
) -> Optional[TurbofanResult]:
    """Find the fan pressure ratio minimizing TSFC at fixed BPR/OPR/TIT."""
    best: Optional[TurbofanResult] = None
    upper = min(fpr_max, base_cfg.opr - 0.1)
    if upper <= fpr_min:
        return None
    for fpr in np.linspace(fpr_min, upper, samples):
        res = run_turbofan(replace(base_cfg, fpr=float(fpr)))
        if res.feasible and (best is None or res.tsfc_kg_n_s < best.tsfc_kg_n_s):
            best = res
    return best
