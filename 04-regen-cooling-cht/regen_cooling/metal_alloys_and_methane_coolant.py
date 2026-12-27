"""Wall alloy and liquid/supercritical methane coolant properties."""

from dataclasses import dataclass
from typing import Dict


@dataclass(frozen=True)
class Alloy:
    name: str
    k_w_m_k: float  # Representative thermal conductivity at operating temp [W/(m*K)]
    t_max_limit_k: float  # Conservative continuous hot-gas wall temp limit [K]
    density_kg_m3: float
    cp_j_kg_k: float
    color: str
    note: str


@dataclass(frozen=True)
class CoolantProps:
    name: str
    inlet_temp_k: float
    inlet_pressure_pa: float  # Keep > P_crit (45.99 bar for CH4) to avoid film boiling!
    density_kg_m3: float
    cp_j_kg_k: float
    viscosity_pa_s: float
    k_w_m_k: float

    @property
    def prandtl(self) -> float:
        return self.viscosity_pa_s * self.cp_j_kg_k / self.k_w_m_k


ALLOYS: Dict[str, Alloy] = {
    "Inconel 718": Alloy(
        name="Inconel 718",
        k_w_m_k=19.0,  # ~11 W/mK at RT rising to ~22 W/mK at 1000 K
        t_max_limit_k=1000.0,
        density_kg_m3=8190.0,
        cp_j_kg_k=435.0,
        color="#d95f02",
        note="High strength at temp, but low conductivity drives huge wall ΔT",
    ),
    "CuCrZr": Alloy(
        name="CuCrZr",
        k_w_m_k=320.0,
        t_max_limit_k=850.0,
        density_kg_m3=8900.0,
        cp_j_kg_k=385.0,
        color="#0b6e99",
        note="Industry copper alloy; superb conduction, moderate softening limit",
    ),
    "GRCop-42": Alloy(
        name="GRCop-42",
        k_w_m_k=310.0,
        t_max_limit_k=950.0,
        density_kg_m3=8890.0,
        cp_j_kg_k=380.0,
        color="#1b9e77",
        note="NASA dispersion-strengthened copper; high k + high temp margin",
    ),
}

# Supercritical liquid methane (operating at 50 bar > P_crit = 45.99 bar -> single-phase!)
COOLANT_LCH4 = CoolantProps(
    name="Supercritical LCH4 (50 bar)",
    inlet_temp_k=115.0,
    inlet_pressure_pa=50.0e5,
    density_kg_m3=380.0,
    cp_j_kg_k=3450.0,
    viscosity_pa_s=1.10e-4,
    k_w_m_k=0.17,
)
