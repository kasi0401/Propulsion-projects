"""International Standard Atmosphere (ISA) model from 0 m to 20,000 m."""

from dataclasses import dataclass
import math

G0 = 9.80665  # m/s^2
R_AIR = 287.05287  # J/(kg*K)
GAMMA_AIR = 1.4
T0_SL = 288.15  # K
P0_SL = 101325.0  # Pa
LAPSE_TROP = 0.0065  # K/m
H_TROP = 11000.0  # m
H_STRAT_TOP = 20000.0  # m


@dataclass(frozen=True)
class AtmosphereState:
    altitude_m: float
    temperature_k: float
    pressure_pa: float
    density_kg_m3: float
    speed_of_sound_m_s: float


def isa_atmosphere(altitude_m: float, gamma: float = GAMMA_AIR) -> AtmosphereState:
    """Return ISA static properties at geometric altitude (0 to 20,000 m)."""
    if altitude_m < 0.0 or altitude_m > H_STRAT_TOP:
        raise ValueError(
            f"altitude_m must be between 0 and {H_STRAT_TOP:.0f} m, got {altitude_m}"
        )

    if altitude_m <= H_TROP:
        t = T0_SL - LAPSE_TROP * altitude_m
        p = P0_SL * (t / T0_SL) ** (G0 / (R_AIR * LAPSE_TROP))
    else:
        t11 = T0_SL - LAPSE_TROP * H_TROP
        p11 = P0_SL * (t11 / T0_SL) ** (G0 / (R_AIR * LAPSE_TROP))
        t = t11
        p = p11 * math.exp(-G0 * (altitude_m - H_TROP) / (R_AIR * t11))

    rho = p / (R_AIR * t)
    a = math.sqrt(gamma * R_AIR * t)
    return AtmosphereState(
        altitude_m=altitude_m,
        temperature_k=t,
        pressure_pa=p,
        density_kg_m3=rho,
        speed_of_sound_m_s=a,
    )
