"""Thermodynamic definitions for standard liquid rocket propellants."""

from dataclasses import dataclass
from typing import Dict


@dataclass(frozen=True)
class Propellant:
    """Single propellant (or pre-mixed solution) represented by an equivalent formula."""

    name: str
    cea_name: str
    # Equivalent atoms per mole of representative formula (C, H, O)
    atoms_c: float
    atoms_h: float
    atoms_o: float
    molar_mass_kg_mol: float  # kg/mol
    enthalpy_f_j_mol: float  # Standard enthalpy of formation at injection state [J/mol]
    density_kg_m3: float  # Bulk liquid storage density [kg/m^3]
    injection_temp_k: float


@dataclass(frozen=True)
class PropellantPair:
    key: str
    label: str
    oxidizer: Propellant
    fuel: Propellant
    of_min: float
    of_max: float
    l_star_m: float  # Typical characteristic length L* [m] (Sutton & Biblarz / Huzel & Huang)
    color: str
    # Published NASA CEA reference point at Pc=30 bar, ideal SL expansion (for parity table)
    cea_ref_of: float
    cea_ref_tc_k: float
    cea_ref_cstar_m_s: float
    cea_ref_isp_sl_s: float


# Standard NASA CEA reactant properties (including liquid enthalpy offsets for cryogens)
LOX = Propellant(
    name="LOX (90 K)",
    cea_name="LOX",
    atoms_c=0.0,
    atoms_h=0.0,
    atoms_o=2.0,
    molar_mass_kg_mol=0.0319988,
    enthalpy_f_j_mol=-12979.0,  # O2(L) at 90.17 K
    density_kg_m3=1141.0,
    injection_temp_k=90.17,
)

# 90 wt% H2O2(L) + 10 wt% H2O(L) equivalent per 1 kg basis -> scaled to effective molar mass
# Per 1 kg of 90% HTP:
#   n_H2O2 = 0.90 / 0.0340147 = 26.4591 mol
#   n_H2O  = 0.10 / 0.0180153 = 5.5508 mol
#   Total H = 2*(26.4591 + 5.5508) = 64.0199 mol/kg
#   Total O = 2*26.4591 + 5.5508    = 58.4691 mol/kg
#   h_in    = 26.4591*(-187780) + 5.5508*(-285830) = -6.5551e6 J/kg
# Multiply by 0.031240 kg/mol (avg molar mass) to keep unit-consistent per-mole basis:
_HTP90_N_PER_KG = 0.90 / 0.0340147 + 0.10 / 0.0180153
_HTP90_M = 1.0 / _HTP90_N_PER_KG
_HTP90_H_MOL = (0.90 / 0.0340147 * 2.0 + 0.10 / 0.0180153 * 2.0) * _HTP90_M
_HTP90_O_MOL = (0.90 / 0.0340147 * 2.0 + 0.10 / 0.0180153 * 1.0) * _HTP90_M
_HTP90_HF = (
    (0.90 / 0.0340147) * (-187780.0) + (0.10 / 0.0180153) * (-285830.0)
) * _HTP90_M

HTP_90 = Propellant(
    name="90% HTP (298 K)",
    cea_name="H2O2(90%)",
    atoms_c=0.0,
    atoms_h=_HTP90_H_MOL,
    atoms_o=_HTP90_O_MOL,
    molar_mass_kg_mol=_HTP90_M,
    enthalpy_f_j_mol=_HTP90_HF,
    density_kg_m3=1390.0,
    injection_temp_k=298.15,
)

RP1 = Propellant(
    name="RP-1 / Kerosene (298 K)",
    cea_name="RP-1",
    # NASA CEA standard RP-1 pseudo-molecule: C1 H1.9423
    atoms_c=1.0,
    atoms_h=1.9423,
    atoms_o=0.0,
    molar_mass_kg_mol=0.0139686,
    enthalpy_f_j_mol=-24717.0,  # ~ -1.77 MJ/kg (NASA CEA RP-1)
    density_kg_m3=810.0,
    injection_temp_k=298.15,
)

LCH4 = Propellant(
    name="Liquid Methane (112 K)",
    cea_name="CH4(L)",
    atoms_c=1.0,
    atoms_h=4.0,
    atoms_o=0.0,
    molar_mass_kg_mol=0.0160425,
    enthalpy_f_j_mol=-89180.0,  # CH4(L) at boiling point 111.66 K
    density_kg_m3=422.6,
    injection_temp_k=111.66,
)

PROPELLANT_PAIRS: Dict[str, PropellantPair] = {
    "LOX/RP-1": PropellantPair(
        key="LOX/RP-1",
        label="LOX / RP-1",
        oxidizer=LOX,
        fuel=RP1,
        of_min=1.4,
        of_max=3.8,
        l_star_m=1.15,  # Sutton & Biblarz typical: 1.0 - 1.27 m
        color="#d95f02",
        cea_ref_of=2.3,
        cea_ref_tc_k=3475.0,
        cea_ref_cstar_m_s=1770.0,
        cea_ref_isp_sl_s=270.0,
    ),
    "LOX/CH4": PropellantPair(
        key="LOX/CH4",
        label="LOX / LCH4",
        oxidizer=LOX,
        fuel=LCH4,
        of_min=2.0,
        of_max=4.6,
        l_star_m=1.05,  # Typical methalox: 0.9 - 1.2 m
        color="#0b6e99",
        cea_ref_of=3.2,
        cea_ref_tc_k=3440.0,
        cea_ref_cstar_m_s=1825.0,
        cea_ref_isp_sl_s=279.0,
    ),
    "HTP/RP-1": PropellantPair(
        key="HTP/RP-1",
        label="90% HTP / RP-1",
        oxidizer=HTP_90,
        fuel=RP1,
        of_min=4.5,
        of_max=9.5,
        l_star_m=1.25,
        color="#1b9e77",
        cea_ref_of=6.6,
        cea_ref_tc_k=2820.0,
        cea_ref_cstar_m_s=1590.0,
        cea_ref_isp_sl_s=244.0,
    ),
}
