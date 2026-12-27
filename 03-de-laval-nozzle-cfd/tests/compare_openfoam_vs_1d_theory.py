"""Overlay real OpenFOAM 14 (shockFluid) 2D axisymmetric CFD against Level 1 & Level 2."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nozzle_design import build_rao_bell_nozzle, solve_flow_regime, solve_quasi1d_euler

ROOT = Path(__file__).parent
SPEC_PATH = ROOT.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
OUT_DIR = ROOT / "results"
OF_CSV = OUT_DIR / "openfoam" / "centerline_0p6ms.csv"

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "figure.dpi": 160,
        "savefig.bbox": "tight",
    }
)


def main() -> None:
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    geom = spec["geometry"]
    gas = spec["chamber_gas"]

    r_t = float(geom["throat_diameter_m"]) / 2.0
    r_e = float(geom["exit_diameter_m"]) / 2.0
    r_c = float(geom["chamber_diameter_m"]) / 2.0
    conv_deg = float(geom["converging_half_angle_deg"])
    pc = float(spec["pc_pa"])
    tc = float(gas["tc_k"])
    gamma = float(gas["gamma"])
    r_spec = float(gas["r_specific_j_kg_k"])

    rao = build_rao_bell_nozzle(r_t, r_e, r_c, l_chamber=0.06, conv_half_angle_deg=conv_deg, bell_pct=0.80)
    level1 = solve_flow_regime("1D Ideal", rao.x_m, rao.r_m, pc, tc, 101_325.0, gamma, r_spec)
    level2 = solve_quasi1d_euler(
        rao.x_m, rao.r_m, pc, tc, 101_325.0, gamma, r_spec,
        n_cells=320, cfl=0.8, max_iter=21200,
    )
    of_df = pd.read_csv(OF_CSV)
    of_x_mm = of_df["x"].to_numpy() * 1000.0
    of_ma = of_df["Ma"].to_numpy()
    of_p_kpa = of_df["p"].to_numpy() / 1000.0
    of_t_k = of_df["T"].to_numpy()

    x_exit_mm = float(rao.x_m[-1]) * 1000.0

    # 3-panel overlay: Mach, Static Pressure, Static Temperature (nozzle + plume!)
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9))
    fig.suptitle(
        "Real OpenFOAM 14 (2D Axisymmetric shockFluid, t=0.6 ms) vs. Level 1 & Level 2 Baselines",
        fontsize=12.8,
        fontweight="bold",
        y=1.01,
    )

    # Panel 1: Mach
    ax = axes[0]
    ax.plot(level1.x_m * 1000, level1.mach, "-", color="#111111", lw=2.1, label="Level 1: Exact 1D Theory")
    ax.plot(level2.x_m * 1000, level2.mach, "--", color="#1b9e77", lw=1.8, label="Level 2: Quasi-1D Euler (N=320)")
    ax.plot(of_x_mm, of_ma, "-", color="#d95f02", lw=2.3, label="Level 3: OpenFOAM 14 (2D Axi)")
    ax.axvline(0.0, color="#777777", ls=":", lw=0.9, label="Throat (x=0)")
    ax.axvline(x_exit_mm, color="#0b6e99", ls="--", lw=1.0, alpha=0.8, label="Nozzle Exit")
    ax.axvspan(x_exit_mm, float(of_x_mm.max()), color="#0b6e99", alpha=0.06)
    ax.set_xlabel("Axial Position, x  [mm]")
    ax.set_ylabel("Mach Number, M")
    ax.set_title("Centerline Mach & Plume Shock Diamonds")
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel 2: Pressure (log scale)
    ax = axes[1]
    ax.plot(level1.x_m * 1000, level1.pressure_pa / 1000.0, "-", color="#111111", lw=2.1, label="Level 1: Exact 1D")
    ax.plot(level2.x_m * 1000, level2.pressure_pa / 1000.0, "--", color="#1b9e77", lw=1.8, label="Level 2: Quasi-1D Euler")
    ax.plot(of_x_mm, of_p_kpa, "-", color="#d95f02", lw=2.3, label="Level 3: OpenFOAM 14")
    ax.axhline(101.325, color="#555555", ls=":", lw=1.0, label="Ambient (101.3 kPa)")
    ax.axvline(0.0, color="#777777", ls=":", lw=0.9)
    ax.axvline(x_exit_mm, color="#0b6e99", ls="--", lw=1.0, alpha=0.8)
    ax.axvspan(x_exit_mm, float(of_x_mm.max()), color="#0b6e99", alpha=0.06)
    ax.set_yscale("log")
    ax.set_xlabel("Axial Position, x  [mm]")
    ax.set_ylabel("Static Pressure, P  [kPa]")
    ax.set_title("Static Pressure (Log Scale)")
    ax.legend(fontsize=7.6, loc="lower left")

    # Panel 3: Temperature
    ax = axes[2]
    ax.plot(level1.x_m * 1000, level1.temperature_k, "-", color="#111111", lw=2.1, label="Level 1: Exact 1D")
    ax.plot(level2.x_m * 1000, level2.temperature_k, "--", color="#1b9e77", lw=1.8, label="Level 2: Quasi-1D Euler")
    ax.plot(of_x_mm, of_t_k, "-", color="#d95f02", lw=2.3, label="Level 3: OpenFOAM 14")
    ax.axvline(0.0, color="#777777", ls=":", lw=0.9)
    ax.axvline(x_exit_mm, color="#0b6e99", ls="--", lw=1.0, alpha=0.8)
    ax.axvspan(x_exit_mm, float(of_x_mm.max()), color="#0b6e99", alpha=0.06)
    ax.set_xlabel("Axial Position, x  [mm]")
    ax.set_ylabel("Static Temperature, T  [K]")
    ax.set_title("Static Temperature (Chamber → Plume)")
    ax.legend(fontsize=7.6, loc="lower left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "openfoam_vs_1d_validation.png")
    plt.close(fig)

    # Read actual mass flow at 0.6 ms (scale 2-deg wedge -> 360 deg full circle = * 180)
    mdot_file = ROOT / "openfoam_case" / "postProcessing" / "massInlet" / "0" / "surfaceFieldValue.dat"
    last_line = [ln for ln in mdot_file.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")][-1]
    mdot_wedge = abs(float(last_line.split()[1]))
    mdot_of_full = mdot_wedge * 180.0
    mdot_ideal_p2 = float(spec["mass_flow"]["total_kg_s"]) * float(spec["performance"]["eta_cstar"])

    # Quantitative station parity table
    rows = []
    for xm in [-80.0, -40.0, -20.0, 0.0, 20.0, 40.0, x_exit_mm]:
        i_o = int(np.argmin(np.abs(of_x_mm - xm)))
        i_1 = int(np.argmin(np.abs(level1.x_m * 1000.0 - xm)))
        rows.append(
            {
                "x_mm": round(xm, 1),
                "OF_Ma": round(float(of_ma[i_o]), 3),
                "1D_Ma": round(float(level1.mach[i_1]), 3),
                "OF_P_kPa": round(float(of_p_kpa[i_o]), 1),
                "1D_P_kPa": round(float(level1.pressure_pa[i_1]) / 1000.0, 1),
                "OF_T_K": round(float(of_t_k[i_o]), 1),
                "1D_T_K": round(float(level1.temperature_k[i_1]), 1),
            }
        )
    df_cmp = pd.DataFrame(rows)
    df_cmp.to_csv(OUT_DIR / "openfoam_vs_1d_parity.csv", index=False)

    # Plume shock-diamond stats
    plume_mask = of_x_mm > x_exit_mm
    plume_ma = of_ma[plume_mask]
    plume_x = of_x_mm[plume_mask]
    i_peak = int(np.argmax(plume_ma))

    print("=== OpenFOAM 14 (0.6 ms) vs. Level 1 Exact 1D Parity ===")
    print(df_cmp.to_string(index=False))
    print(f"\nMass flow (full 360°): OpenFOAM = {mdot_of_full:.3f} kg/s | P2 Ideal (η_c*=1) = {mdot_ideal_p2:.3f} kg/s | Diff = {abs(mdot_of_full - mdot_ideal_p2)/mdot_ideal_p2*100:.2f}%")
    print(f"Peak plume Mach: {plume_ma[i_peak]:.3f} at x = {plume_x[i_peak]:.1f} mm")
    print(f"Saved plot: {OUT_DIR / 'openfoam_vs_1d_validation.png'}")


if __name__ == "__main__":
    main()
