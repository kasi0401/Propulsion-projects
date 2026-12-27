"""Single-spool turbojet cycle analysis (ideal or real, optional afterburner)."""

from dataclasses import dataclass
import math
from typing import Dict, Optional, Tuple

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
class TurbojetConfig:
    mach: float
    altitude_m: float
    opr: float  # Compressor total pressure ratio pi_c
    tit_k: float  # Turbine inlet total temperature T04 [K]
    qr_j_kg: float = 43.0e6  # Lower heating value (Jet-A) [J/kg]
    # Component efficiencies & pressure recovery factors
    eta_c: float = 0.87
    eta_t: float = 0.89
    eta_b: float = 0.98
    eta_m: float = 0.99
    pi_d: Optional[float] = None  # If None, uses MIL-E-5008B * 0.98 subsonic baseline
    pi_b: float = 0.95
    pi_n: float = 0.98
    eta_n: float = 1.0
    # Optional afterburner
    afterburner_temp_k: Optional[float] = None
    pi_ab: float = 0.96
    eta_ab: float = 0.92
    # Gas models
    cold_gas: GasModel = COLD_AIR
    hot_gas: GasModel = HOT_GAS
    nozzle_type: NozzleType = "converging"

    @classmethod
    def ideal(
        cls,
        mach: float,
        altitude_m: float,
        opr: float,
        tit_k: float,
        qr_j_kg: float = 43.0e6,
        nozzle_type: NozzleType = "cd_ideal",
    ) -> "TurbojetConfig":
        """Create an ideal air-standard Brayton turbojet configuration."""
        return cls(
            mach=mach,
            altitude_m=altitude_m,
            opr=opr,
            tit_k=tit_k,
            qr_j_kg=qr_j_kg,
            eta_c=1.0,
            eta_t=1.0,
            eta_b=1.0,
            eta_m=1.0,
            pi_d=1.0,
            pi_b=1.0,
            pi_n=1.0,
            eta_n=1.0,
            cold_gas=COLD_AIR,
            hot_gas=COLD_AIR,
            nozzle_type=nozzle_type,
        )


@dataclass(frozen=True)
class TurbojetResult:
    config: TurbojetConfig
    feasible: bool
    reason: str
    specific_thrust_n_s_kg: float
    tsfc_kg_n_s: float
    fuel_to_air: float
    fuel_to_air_ab: float
    v0_m_s: float
    nozzle: Optional[NozzleResult]
    eta_thermal: float
    eta_propulsive: float
    eta_overall: float
    pi_t: float
    stations: Dict[str, Tuple[float, float]]  # label -> (T0 [K], P0 [Pa])

    @property
    def tsfc_g_kn_s(self) -> float:
        return self.tsfc_kg_n_s * 1.0e6

    @property
    def tsfc_mg_n_s(self) -> float:
        return self.tsfc_kg_n_s * 1.0e6


def _infeasible(cfg: TurbojetConfig, reason: str, v0: float = 0.0) -> TurbojetResult:
    return TurbojetResult(
        config=cfg,
        feasible=False,
        reason=reason,
        specific_thrust_n_s_kg=math.nan,
        tsfc_kg_n_s=math.nan,
        fuel_to_air=math.nan,
        fuel_to_air_ab=math.nan,
        v0_m_s=v0,
        nozzle=None,
        eta_thermal=math.nan,
        eta_propulsive=math.nan,
        eta_overall=math.nan,
        pi_t=math.nan,
        stations={},
    )


def run_turbojet(cfg: TurbojetConfig) -> TurbojetResult:
    """Solve 1D station-by-station cycle for a single-spool turbojet."""
    if cfg.opr <= 1.0:
        return _infeasible(cfg, "OPR must be > 1.0")

    atm = isa_atmosphere(cfg.altitude_m, gamma=cfg.cold_gas.gamma)
    t_a = atm.temperature_k
    p_a = atm.pressure_pa
    a_0 = math.sqrt(cfg.cold_gas.gamma * cfg.cold_gas.R * t_a)
    v_0 = cfg.mach * a_0

    gc = cfg.cold_gas
    gt = cfg.hot_gas
    exp_c = (gc.gamma - 1.0) / gc.gamma
    exp_t = (gt.gamma - 1.0) / gt.gamma

    # Station 0: Freestream stagnation
    t00 = stagnation_temperature(t_a, cfg.mach, gc.gamma)
    p00 = stagnation_pressure(p_a, cfg.mach, gc.gamma)

    # Station 2: Diffuser / inlet exit
    pi_d = cfg.pi_d
    if pi_d is None:
        pi_d = 0.98 * mil_e_5008b_inlet_recovery(cfg.mach)
    t02 = t00
    p02 = pi_d * p00

    # Station 3: Compressor exit
    p03 = cfg.opr * p02
    tau_c = 1.0 + (cfg.opr**exp_c - 1.0) / cfg.eta_c
    t03 = t02 * tau_c
    w_c = gc.cp * (t03 - t02)

    # Station 4: Combustor exit (Turbine inlet)
    t04 = cfg.tit_k
    if t04 <= t03:
        return _infeasible(cfg, f"TIT ({t04:.1f} K) <= T03 ({t03:.1f} K)", v_0)
    p04 = cfg.pi_b * p03
    denom = cfg.eta_b * cfg.qr_j_kg - gt.cp * t04
    if denom <= 0.0:
        return _infeasible(cfg, "TIT exceeds adiabatic flame energy ceiling", v_0)
    f = (gt.cp * t04 - gc.cp * t03) / denom
    if f <= 0.0:
        return _infeasible(cfg, "Computed fuel-to-air ratio <= 0", v_0)

    # Station 5: Turbine exit (work balance matches compressor)
    dt_t = w_c / (cfg.eta_m * (1.0 + f) * gt.cp)
    t05 = t04 - dt_t
    if t05 <= 0.0:
        return _infeasible(cfg, "Turbine exit temperature <= 0 K", v_0)
    pi_t_base = 1.0 - (1.0 / cfg.eta_t) * (1.0 - t05 / t04)
    if pi_t_base <= 0.0:
        return _infeasible(cfg, "Turbine cannot supply required compressor work", v_0)
    pi_t = pi_t_base ** (1.0 / exp_t)
    p05 = pi_t * p04

    stations: Dict[str, Tuple[float, float]] = {
        "0": (t00, p00),
        "2": (t02, p02),
        "3": (t03, p03),
        "4": (t04, p04),
        "5": (t05, p05),
    }

    # Optional afterburner (Station 5 -> 7)
    t0_noz = t05
    p0_noz = p05
    f_ab = 0.0
    if cfg.afterburner_temp_k is not None:
        t07 = cfg.afterburner_temp_k
        if t07 <= t05:
            return _infeasible(
                cfg, f"Afterburner temp ({t07:.1f} K) <= T05 ({t05:.1f} K)", v_0
            )
        p07 = cfg.pi_ab * p05
        ab_denom = cfg.eta_ab * cfg.qr_j_kg - gt.cp * t07
        if ab_denom <= 0.0:
            return _infeasible(cfg, "Afterburner temperature exceeds energy ceiling", v_0)
        f_ab = (1.0 + f) * gt.cp * (t07 - t05) / ab_denom
        t0_noz = t07
        p0_noz = p07
        stations["7"] = (t07, p07)

    if p0_noz * cfg.pi_n <= p_a:
        return _infeasible(cfg, "Nozzle total pressure <= ambient pressure", v_0)

    # Station 9: Exhaust nozzle
    noz = solve_nozzle(
        t0_in=t0_noz,
        p0_in=p0_noz,
        p_ambient=p_a,
        gas=gt,
        pi_n=cfg.pi_n,
        eta_n=cfg.eta_n,
        nozzle_type=cfg.nozzle_type,
    )
    stations["9"] = (t0_noz, cfg.pi_n * p0_noz)

    f_tot = f + f_ab
    f_spec = (1.0 + f_tot) * noz.specific_gross_thrust_n_s_kg - v_0
    if f_spec <= 0.0:
        return _infeasible(cfg, "Net specific thrust <= 0", v_0)

    tsfc = f_tot / f_spec

    # Jet kinetic power and efficiencies (uses effective velocity if under-expanded)
    v_eff = noz.specific_gross_thrust_n_s_kg
    delta_ke = 0.5 * ((1.0 + f_tot) * v_eff * v_eff - v_0 * v_0)
    q_in = f_tot * cfg.qr_j_kg
    eta_th = delta_ke / q_in if q_in > 0.0 else math.nan
    eta_p = (f_spec * v_0) / delta_ke if (delta_ke > 0.0 and v_0 > 0.0) else 0.0
    eta_o = (f_spec * v_0) / q_in if (q_in > 0.0 and v_0 > 0.0) else 0.0

    return TurbojetResult(
        config=cfg,
        feasible=True,
        reason="OK",
        specific_thrust_n_s_kg=f_spec,
        tsfc_kg_n_s=tsfc,
        fuel_to_air=f,
        fuel_to_air_ab=f_ab,
        v0_m_s=v_0,
        nozzle=noz,
        eta_thermal=eta_th,
        eta_propulsive=eta_p,
        eta_overall=eta_o,
        pi_t=pi_t,
        stations=stations,
    )
