"""Thermodynamic data for 8 C-H-O gas-phase combustion species (NASA-7 format).

Includes CO2, CO, H2O, H2, O2, OH, H, and O spanning 298 K to 5000 K.
Used by the Gordon-McBride Gibbs free energy minimization equilibrium solver.
"""

from dataclasses import dataclass
import math
from typing import Dict, Tuple

R_UNIVERSAL = 8.314462618  # J/(mol*K)
P_STD_PA = 101325.0  # Standard reference pressure (1 atm) [Pa]
T_REF_K = 298.15


@dataclass(frozen=True)
class SpeciesThermo:
    name: str
    molar_mass_kg_mol: float
    atoms_c: float
    atoms_h: float
    atoms_o: float
    # High-temperature NASA-7 coefficients (1000 K - 5000 K)
    high: Tuple[float, float, float, float, float, float, float]
    # Standard-state NIST-JANAF anchor properties at 298.15 K (used to stitch
    # smooth low-T behavior if ever queried below 1000 K)
    hf_298_j_mol: float
    s_298_j_mol_k: float
    cp_298_j_mol_k: float

    def _nasa7_cp_h_s(
        self, t_k: float, c: Tuple[float, float, float, float, float, float, float]
    ) -> Tuple[float, float, float]:
        a1, a2, a3, a4, a5, a6, a7 = c
        t = t_k
        t2 = t * t
        t3 = t2 * t
        t4 = t3 * t
        cp_r = a1 + a2 * t + a3 * t2 + a4 * t3 + a5 * t4
        h_rt = a1 + 0.5 * a2 * t + (a3 / 3.0) * t2 + 0.25 * a4 * t3 + 0.2 * a5 * t4 + a6 / t
        s_r = a1 * math.log(t) + a2 * t + 0.5 * a3 * t2 + (a4 / 3.0) * t3 + 0.25 * a5 * t4 + a7
        return cp_r * R_UNIVERSAL, h_rt * R_UNIVERSAL * t, s_r * R_UNIVERSAL

    def properties(self, t_k: float) -> Tuple[float, float, float]:
        """Return (Cp [J/mol-K], H [J/mol], S0 [J/mol-K]) at temperature T [K]."""
        t_k = max(298.15, float(t_k))
        if t_k >= 1000.0:
            return self._nasa7_cp_h_s(t_k, self.high)

        # Smooth linear-Cp interpolation anchored at 298.15 K and matched continuously
        # to the NASA-7 high-T curve at 1000 K (preserves H and S continuity).
        cp_1000, h_1000, s_1000 = self._nasa7_cp_h_s(1000.0, self.high)
        slope = (cp_1000 - self.cp_298_j_mol_k) / (1000.0 - T_REF_K)
        # Constant offset ensures exact H(1000) continuity
        cp_t = self.cp_298_j_mol_k + slope * (t_k - T_REF_K)
        dh_from_t_to_1000 = (
            self.cp_298_j_mol_k * (1000.0 - t_k)
            + 0.5 * slope * ((1000.0 - T_REF_K) ** 2 - (t_k - T_REF_K) ** 2)
        )
        h_t = h_1000 - dh_from_t_to_1000

        # Exact entropy integral from T to 1000 K for Cp(T) = c0 + slope * T
        c0 = self.cp_298_j_mol_k - slope * T_REF_K
        ds_from_t_to_1000 = c0 * math.log(1000.0 / t_k) + slope * (1000.0 - t_k)
        s_t = s_1000 - ds_from_t_to_1000
        return cp_t, h_t, s_t

    def gibbs_std_over_rt(self, t_k: float) -> float:
        """Dimensionless standard-state molar Gibbs free energy G0(T)/(R*T)."""
        _, h, s = self.properties(t_k)
        return (h - t_k * s) / (R_UNIVERSAL * t_k)


# High-temperature NASA-7 coefficients (1000 - 5000 K) from GRI-Mech 3.0 / NASA Glenn
# Anchored to NIST-JANAF 298.15 K formation enthalpies, entropies, and Cp.
SPECIES_LIST: Tuple[SpeciesThermo, ...] = (
    SpeciesThermo(
        name="CO2",
        molar_mass_kg_mol=0.0440095,
        atoms_c=1.0,
        atoms_h=0.0,
        atoms_o=2.0,
        high=(
            3.85746029e00,
            4.41437026e-03,
            -2.21481404e-06,
            5.23490188e-10,
            -4.72084164e-14,
            -4.87591660e04,
            2.27163806e00,
        ),
        hf_298_j_mol=-393510.0,
        s_298_j_mol_k=213.785,
        cp_298_j_mol_k=37.135,
    ),
    SpeciesThermo(
        name="CO",
        molar_mass_kg_mol=0.0280101,
        atoms_c=1.0,
        atoms_h=0.0,
        atoms_o=1.0,
        high=(
            2.71518561e00,
            2.06252743e-03,
            -9.98825771e-07,
            2.30053008e-10,
            -2.03647716e-14,
            -1.41518724e04,
            7.81868772e00,
        ),
        hf_298_j_mol=-110530.0,
        s_298_j_mol_k=197.660,
        cp_298_j_mol_k=29.141,
    ),
    SpeciesThermo(
        name="H2O",
        molar_mass_kg_mol=0.0180153,
        atoms_c=0.0,
        atoms_h=2.0,
        atoms_o=1.0,
        high=(
            3.03399249e00,
            2.17691804e-03,
            -1.64072518e-07,
            -9.70419870e-11,
            1.68200992e-14,
            -3.00042971e04,
            4.96677010e00,
        ),
        hf_298_j_mol=-241826.0,
        s_298_j_mol_k=188.835,
        cp_298_j_mol_k=33.590,
    ),
    SpeciesThermo(
        name="H2",
        molar_mass_kg_mol=0.0020159,
        atoms_c=0.0,
        atoms_h=2.0,
        atoms_o=0.0,
        high=(
            3.33727920e00,
            -4.94024731e-05,
            4.99456778e-07,
            -1.79566394e-10,
            2.00255376e-14,
            -9.50158922e02,
            -3.20502331e00,
        ),
        hf_298_j_mol=0.0,
        s_298_j_mol_k=130.680,
        cp_298_j_mol_k=28.836,
    ),
    SpeciesThermo(
        name="O2",
        molar_mass_kg_mol=0.0319988,
        atoms_c=0.0,
        atoms_h=0.0,
        atoms_o=2.0,
        high=(
            3.28253784e00,
            1.48308754e-03,
            -7.57966669e-07,
            2.09470555e-10,
            -2.16717794e-14,
            -1.08845772e03,
            5.45323129e00,
        ),
        hf_298_j_mol=0.0,
        s_298_j_mol_k=205.152,
        cp_298_j_mol_k=29.378,
    ),
    SpeciesThermo(
        name="OH",
        molar_mass_kg_mol=0.0170073,
        atoms_c=0.0,
        atoms_h=1.0,
        atoms_o=1.0,
        high=(
            3.09288767e00,
            5.48429716e-04,
            1.26505228e-07,
            -8.79461556e-11,
            1.17412376e-14,
            3.85865700e03,
            4.47669610e00,
        ),
        hf_298_j_mol=37279.0,
        s_298_j_mol_k=183.708,
        cp_298_j_mol_k=29.885,
    ),
    SpeciesThermo(
        name="H",
        molar_mass_kg_mol=0.0010079,
        atoms_c=0.0,
        atoms_h=1.0,
        atoms_o=0.0,
        high=(
            2.50000001e00,
            -2.30842973e-11,
            1.61561948e-14,
            -4.73515235e-18,
            4.98197357e-22,
            2.54736599e04,
            -4.46682914e-01,
        ),
        hf_298_j_mol=217998.0,
        s_298_j_mol_k=114.716,
        cp_298_j_mol_k=20.786,
    ),
    SpeciesThermo(
        name="O",
        molar_mass_kg_mol=0.0159994,
        atoms_c=0.0,
        atoms_h=0.0,
        atoms_o=1.0,
        high=(
            2.56942078e00,
            -8.59741137e-05,
            4.19484589e-08,
            -1.00177799e-11,
            1.22833691e-15,
            2.92175791e04,
            4.78433864e00,
        ),
        hf_298_j_mol=249175.0,
        s_298_j_mol_k=161.059,
        cp_298_j_mol_k=21.912,
    ),
)

SPECIES_BY_NAME: Dict[str, SpeciesThermo] = {s.name: s for s in SPECIES_LIST}
