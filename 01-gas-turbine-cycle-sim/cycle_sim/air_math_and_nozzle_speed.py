"""Gas property models, isentropic relations, and converging/C-D nozzle solver."""

from dataclasses import dataclass
import math
from typing import Literal

NozzleType = Literal["converging", "cd_ideal"]


@dataclass(frozen=True)
class GasModel:
    """Calorically perfect gas segment properties."""

    gamma: float
    cp: float  # J/(kg*K)

    @property
    def R(self) -> float:
        return self.cp * (self.gamma - 1.0) / self.gamma

    @property
    def critical_pressure_ratio(self) -> float:
        """P0 / P* for an isentropic sonic throat."""
        return ((self.gamma + 1.0) / 2.0) ** (self.gamma / (self.gamma - 1.0))


COLD_AIR = GasModel(gamma=1.40, cp=1004.5)
HOT_GAS = GasModel(gamma=1.33, cp=1148.0)


def stagnation_temperature(t_static: float, mach: float, gamma: float) -> float:
    return t_static * (1.0 + 0.5 * (gamma - 1.0) * mach * mach)


def stagnation_pressure(p_static: float, mach: float, gamma: float) -> float:
    return p_static * (1.0 + 0.5 * (gamma - 1.0) * mach * mach) ** (
        gamma / (gamma - 1.0)
    )


def mil_e_5008b_inlet_recovery(mach: float) -> float:
    """Standard MIL-E-5008B diffuser ram pressure recovery factor eta_r."""
    if mach <= 1.0:
        return 1.0
    if mach <= 5.0:
        return 1.0 - 0.075 * ((mach - 1.0) ** 1.35)
    return 800.0 / (mach**4 + 935.0)


@dataclass(frozen=True)
class NozzleResult:
    choked: bool
    exit_temperature_k: float
    exit_pressure_pa: float
    exit_velocity_m_s: float
    exit_mach: float
    specific_gross_thrust_n_s_kg: float  # V_e + (P_e - P_a) / (rho_e * V_e)
    area_per_mass_flow_m2_s_kg: float  # A_e / m_dot


def solve_nozzle(
    t0_in: float,
    p0_in: float,
    p_ambient: float,
    gas: GasModel,
    pi_n: float = 1.0,
    eta_n: float = 1.0,
    nozzle_type: NozzleType = "converging",
) -> NozzleResult:
    """Solve an adiabatic converging or ideally expanded C-D nozzle.

    Supports both total-pressure recovery ``pi_n`` (Mattingly convention)
    and adiabatic expansion efficiency ``eta_n``. Set ``eta_n = 1.0`` when
    accounting for losses strictly via ``pi_n``, or vice versa.
    """
    if p0_in <= 0.0 or t0_in <= 0.0 or p_ambient <= 0.0:
        raise ValueError("Nozzle pressures and temperatures must be positive.")
    if not (0.0 < pi_n <= 1.0):
        raise ValueError(f"pi_n must be in (0, 1], got {pi_n}")
    if not (0.0 < eta_n <= 1.0):
        raise ValueError(f"eta_n must be in (0, 1], got {eta_n}")

    g = gas.gamma
    cp = gas.cp
    r = gas.R
    p0_eff = pi_n * p0_in

    if p0_eff <= p_ambient:
        return NozzleResult(
            choked=False,
            exit_temperature_k=t0_in,
            exit_pressure_pa=p_ambient,
            exit_velocity_m_s=0.0,
            exit_mach=0.0,
            specific_gross_thrust_n_s_kg=0.0,
            area_per_mass_flow_m2_s_kg=math.inf,
        )

    exp = (g - 1.0) / g

    if nozzle_type == "cd_ideal":
        t_exit_s = t0_in * (p_ambient / p0_eff) ** exp
        t_exit = t0_in - eta_n * (t0_in - t_exit_s)
        v_exit = math.sqrt(max(0.0, 2.0 * cp * (t0_in - t_exit)))
        p_exit = p_ambient
        m_exit = v_exit / math.sqrt(g * r * t_exit)
        rho_exit = p_exit / (r * t_exit)
        area_per_mdot = 1.0 / (rho_exit * v_exit) if v_exit > 0.0 else math.inf
        return NozzleResult(
            choked=p0_eff / p_ambient >= gas.critical_pressure_ratio,
            exit_temperature_k=t_exit,
            exit_pressure_pa=p_exit,
            exit_velocity_m_s=v_exit,
            exit_mach=m_exit,
            specific_gross_thrust_n_s_kg=v_exit,
            area_per_mass_flow_m2_s_kg=area_per_mdot,
        )

    # Converging nozzle: check real critical pressure ratio
    term = 1.0 - (1.0 / eta_n) * ((g - 1.0) / (g + 1.0))
    if term <= 0.0:
        raise ValueError(f"Unphysical nozzle efficiency eta_n={eta_n} for gamma={g}")
    p_crit_over_p0 = term ** (g / (g - 1.0))
    npr = p0_eff / p_ambient
    npr_crit = 1.0 / p_crit_over_p0

    if npr >= npr_crit:
        # Choked at M_e = 1
        t_exit = t0_in * (2.0 / (g + 1.0))
        p_exit = p0_eff * p_crit_over_p0
        v_exit = math.sqrt(g * r * t_exit)
        rho_exit = p_exit / (r * t_exit)
        area_per_mdot = 1.0 / (rho_exit * v_exit)
        f_gross_spec = v_exit + (p_exit - p_ambient) * area_per_mdot
        return NozzleResult(
            choked=True,
            exit_temperature_k=t_exit,
            exit_pressure_pa=p_exit,
            exit_velocity_m_s=v_exit,
            exit_mach=1.0,
            specific_gross_thrust_n_s_kg=f_gross_spec,
            area_per_mass_flow_m2_s_kg=area_per_mdot,
        )

    # Unchoked: expands to P_e = P_a
    t_exit_s = t0_in * (p_ambient / p0_eff) ** exp
    t_exit = t0_in - eta_n * (t0_in - t_exit_s)
    v_exit = math.sqrt(max(0.0, 2.0 * cp * (t0_in - t_exit)))
    p_exit = p_ambient
    m_exit = v_exit / math.sqrt(g * r * t_exit)
    rho_exit = p_exit / (r * t_exit)
    area_per_mdot = 1.0 / (rho_exit * v_exit) if v_exit > 0.0 else math.inf
    return NozzleResult(
        choked=False,
        exit_temperature_k=t_exit,
        exit_pressure_pa=p_exit,
        exit_velocity_m_s=v_exit,
        exit_mach=m_exit,
        specific_gross_thrust_n_s_kg=v_exit,
        area_per_mass_flow_m2_s_kg=area_per_mdot,
    )
