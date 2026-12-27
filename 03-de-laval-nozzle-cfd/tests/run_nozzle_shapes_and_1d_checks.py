"""Project 3 runner: reads P2 saved_rocket_specs_for_projects3_and_4.json, builds contours, runs flow regimes & CFD."""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from nozzle_design import (
    build_conical_nozzle,
    build_moc_minimum_length,
    build_rao_bell_nozzle,
    export_cad_csv,
    solve_flow_regime,
    solve_quasi1d_euler,
    yplus_first_cell_height,
)
from nozzle_design.create_openfoam_nozzle_files import export_openfoam_case, write_fluent_setup_guide

ROOT = Path(__file__).parent
SPEC_PATH = ROOT.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OPENFOAM_DIR = ROOT / "openfoam_case"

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
    mu = float(gas["viscosity_pa_s"])

    # 1. Generate Contours (Rao 80% bell + 15° Conical + 2D MoC)
    conical = build_conical_nozzle(r_t, r_e, r_c, l_chamber=0.06, conv_half_angle_deg=conv_deg)
    rao = build_rao_bell_nozzle(r_t, r_e, r_c, l_chamber=0.06, conv_half_angle_deg=conv_deg, bell_pct=0.80)

    # Ideal regime sets target exit Mach for 2D planar MoC comparison
    ideal_ref = solve_flow_regime("Ideally Expanded", rao.x_m, rao.r_m, pc, tc, 101325.0, gamma, r_spec)
    moc = build_moc_minimum_length(y_throat=r_t, exit_mach=ideal_ref.m_exit_isentropic, gamma=gamma, n_char=12)

    export_cad_csv(rao, OUT_DIR / "rao_bell_contour_cad.csv")
    export_cad_csv(conical, OUT_DIR / "conical_15deg_contour_cad.csv")

    # 2. Plot Contour Comparison + 2D MoC Characteristic Web
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 7.2))
    ax1.plot(conical.x_m * 1000, conical.r_m * 1000, "--", color="#d95f02", lw=2.0, label=f"15° Conical (L_div = {conical.length_diverging_m*1000:.1f} mm)")
    ax1.plot(rao.x_m * 1000, rao.r_m * 1000, "-", color="#0b6e99", lw=2.4, label=f"Rao 80% Bell (L_div = {rao.length_diverging_m*1000:.1f} mm, θn={rao.theta_n_deg:.1f}°, θe={rao.theta_e_deg:.1f}°)")
    ax1.plot(conical.x_m * 1000, -conical.r_m * 1000, "--", color="#d95f02", lw=2.0)
    ax1.plot(rao.x_m * 1000, -rao.r_m * 1000, "-", color="#0b6e99", lw=2.4)
    ax1.axhline(0, color="#444444", lw=0.8, ls=":")
    ax1.axvline(0, color="#888888", lw=0.8, ls="--")
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_ylabel("Radius, r  [mm]")
    ax1.set_xlabel("Axial Coordinate, x  [mm]  (x = 0 at throat)")
    ax1.set_title("Axisymmetric Nozzle Contour Comparison — 5 kN @ 30 bar LOX/LCH4 (ε = 4.765)")
    ax1.legend(loc="upper left", fontsize=8.8)

    for (x1, y1), (x2, y2) in moc.char_segments:
        ax2.plot([x1 * 1000, x2 * 1000], [y1 * 1000, y2 * 1000], color="#4c9f70", lw=0.75, alpha=0.75)
    ax2.plot(moc.wall_x * 1000, moc.wall_y * 1000, "-", color="#111111", lw=2.4, label=f"MoC Wall (M_e={moc.exit_mach:.2f}, θ_max={moc.theta_max_deg:.1f}°)")
    ax2.axhline(0, color="#444444", lw=0.8, ls=":")
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("Axial Coordinate, x  [mm]")
    ax2.set_ylabel("Half-Height, y  [mm]")
    ax2.set_title("2D Planar Method of Characteristics (MoC) Minimum-Length Wave Web (Upper Half)")
    ax2.legend(loc="upper left", fontsize=8.8)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "contour_comparison_and_moc.png")
    plt.close(fig)

    # 3. Four Flow Regimes (Under-, Ideally, Mildly Over-, Severely Over-Expanded)
    regime_specs = [
        ("Under-Expanded (Pa=20 kPa)", 20_000.0, "#1b9e77", "-"),
        ("Ideally Expanded (Pa=101.3 kPa)", 101_325.0, "#0b6e99", "-"),
        ("Over-Expanded (Pa=350 kPa)", 350_000.0, "#e6ab02", "--"),
        ("Internal Shock (Pa=1500 kPa)", 1_500_000.0, "#d95f02", "-"),
    ]
    regimes = [
        solve_flow_regime(label, rao.x_m, rao.r_m, pc, tc, pa, gamma, r_spec)
        for label, pa, _, _ in regime_specs
    ]

    fig, (ax_m, ax_p) = plt.subplots(1, 2, figsize=(11.4, 4.9))
    for reg, (_, _, col, ls) in zip(regimes, regime_specs):
        ax_m.plot(reg.x_m * 1000, reg.mach, ls=ls, color=col, lw=2.1, label=f"{reg.name} (NPR={reg.npr:.1f})")
        ax_p.plot(reg.x_m * 1000, reg.pressure_pa / 1000.0, ls=ls, color=col, lw=2.1, label=reg.name)
        if reg.summerfield_sep_x_m is not None:
            ax_p.axvline(reg.summerfield_sep_x_m * 1000, color=col, ls=":", lw=1.2, alpha=0.8)

    ax_m.axvline(0, color="#666666", ls=":", lw=0.9)
    ax_m.set_xlabel("Axial Position, x  [mm]")
    ax_m.set_ylabel("Mach Number, M")
    ax_m.set_title("Centerline Mach Number Across Flow Regimes")
    ax_m.legend(fontsize=7.6, loc="upper left")

    ax_p.axvline(0, color="#666666", ls=":", lw=0.9)
    ax_p.set_xlabel("Axial Position, x  [mm]")
    ax_p.set_ylabel("Static Pressure, P  [kPa]")
    ax_p.set_title("Static Pressure & Shock/Separation Locations (Dotted = Summerfield)")
    ax_p.set_yscale("log")
    ax_p.legend(fontsize=7.6, loc="lower left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "flow_regimes_mach_pressure.png")
    plt.close(fig)

    # 4. Real Quasi-1D Compressible Euler CFD + 3-Level Mesh Independence Study
    mesh_levels = [80, 160, 320]
    cfd_runs = [
        solve_quasi1d_euler(
            rao.x_m, rao.r_m, pc, tc, 101_325.0, gamma, r_spec,
            n_cells=n, cfl=0.8, max_iter=60 * n + 2000,
        )
        for n in mesh_levels
    ]
    # Also run a shock-capturing over-expanded CFD case (fixed subsonic back-pressure = 1500 kPa)
    cfd_shock = solve_quasi1d_euler(
        rao.x_m, rao.r_m, pc, tc, 1_500_000.0, gamma, r_spec,
        n_cells=160, cfl=0.75, max_iter=16000, supersonic_outlet=False,
    )
    exact_shock = solve_flow_regime("Shock 1500 kPa", rao.x_m, rao.r_m, pc, tc, 1_500_000.0, gamma, r_spec)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.9))
    ax1.plot(ideal_ref.x_m * 1000, ideal_ref.mach, "-", color="#111111", lw=2.3, label="Exact 1D Isentropic Theory")
    for res, col, ls in zip(cfd_runs, ["#d95f02", "#7570b3", "#1b9e77"], [":", "--", "-."]):
        ax1.plot(res.x_m * 1000, res.mach, ls=ls, color=col, lw=1.7, label=f"Euler CFD (N={res.n_cells}, Δm={res.mass_error_pct:.2f}%)")
    ax1.axvline(0, color="#888888", ls=":", lw=0.9)
    ax1.set_xlabel("Axial Position, x  [mm]")
    ax1.set_ylabel("Mach Number, M")
    ax1.set_title("3-Level Mesh Independence Study vs. Exact Theory")
    ax1.legend(fontsize=8.0, loc="upper left")

    ax2.plot(exact_shock.x_m * 1000, exact_shock.mach, "-", color="#111111", lw=2.2, label="Exact Normal-Shock Theory (Pa=1500 kPa)")
    ax2.plot(cfd_shock.x_m * 1000, cfd_shock.mach, "--", color="#d95f02", lw=1.9, label="Rusanov Euler CFD (N=160)")
    ax2.axhline(1.0, color="#888888", ls=":", lw=0.9)
    ax2.set_xlabel("Axial Position, x  [mm]")
    ax2.set_ylabel("Mach Number, M")
    ax2.set_title("Standing Normal Shock Capture (Severely Over-Expanded)")
    ax2.legend(fontsize=8.2, loc="upper left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "mesh_independence_and_shock_cfd.png")
    plt.close(fig)

    # 5. Export Summary Tables & y+ Calculation
    # Throat properties for y+ = 1 estimate
    t_star = tc * (2.0 / (gamma + 1.0))
    p_star = pc * (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    rho_star = p_star / (r_spec * t_star)
    v_star = math.sqrt(gamma * r_spec * t_star)
    dy_yplus1 = yplus_first_cell_height(1.0, rho_star, v_star, mu, 2.0 * r_t)
    dy_yplus1_um = dy_yplus1 * 1.0e6

    # Conical vs. Rao divergence factor lambda = (1 + cos(theta_e))/2
    lam_con = 0.5 * (1.0 + math.cos(math.radians(15.0)))
    lam_rao = 0.5 * (1.0 + math.cos(math.radians(rao.theta_e_deg)))

    summary_rows = []
    for reg in regimes:
        summary_rows.append(
            {
                "Regime": reg.name,
                "Pa_kPa": round(reg.p_ambient_pa / 1000.0, 2),
                "NPR": round(reg.npr, 2),
                "Exit_Mach_1D": round(float(reg.mach[-1]), 3),
                "Exit_P_kPa": round(float(reg.pressure_pa[-1]) / 1000.0, 2),
                "Internal_Shock": reg.has_internal_normal_shock,
                "Shock_x_mm": round(reg.shock_x_m * 1000.0, 2) if reg.shock_x_m is not None else "-",
                "Summerfield_Sep_x_mm": round(reg.summerfield_sep_x_m * 1000.0, 2) if reg.summerfield_sep_x_m is not None else "-",
                "Thrust_1D_N": round(reg.thrust_1d_n, 1),
            }
        )
    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(OUT_DIR / "regime_summary.csv", index=False)

    mesh_rows = [
        {
            "N_cells": r.n_cells,
            "Iterations": r.iterations,
            "Exit_Mach": round(float(r.mach[-1]), 4),
            "Exact_Exit_Mach": round(ideal_ref.m_exit_isentropic, 4),
            "Exit_Mach_Err_pct": round(abs(float(r.mach[-1]) - ideal_ref.m_exit_isentropic) / ideal_ref.m_exit_isentropic * 100.0, 3),
            "Mass_Flow_Err_pct": round(r.mass_error_pct, 3),
        }
        for r in cfd_runs
    ]
    df_mesh = pd.DataFrame(mesh_rows)
    df_mesh.to_csv(OUT_DIR / "mesh_independence.csv", index=False)

    # Save 1D regime profile CSV for Fluent/OpenFOAM overlay
    pd.DataFrame(
        {
            "x_mm": np.round(ideal_ref.x_m * 1000.0, 4),
            "r_mm": np.round(rao.r_m * 1000.0, 4),
            "M_ideal": np.round(ideal_ref.mach, 4),
            "P_ideal_kPa": np.round(ideal_ref.pressure_pa / 1000.0, 3),
            "T_ideal_K": np.round(ideal_ref.temperature_k, 2),
        }
    ).to_csv(OUT_DIR / "regime_profiles.csv", index=False)

    # 6. Export ready-to-run OpenFOAM case + ANSYS Fluent checklist
    export_openfoam_case(rao, spec, OPENFOAM_DIR, p_ambient_pa=101325.0)
    write_fluent_setup_guide(rao, spec, dy_yplus1_um, ROOT / "OPTIONAL_ansys_fluent_checklist.md")

    # Export geometry JSON for Project 4 (Regenerative Cooling Channel!)
    handoff = {
        "source_project": "03-de-laval-nozzle-cfd",
        "contour_name": rao.name,
        "theta_n_deg": round(rao.theta_n_deg, 2),
        "theta_e_deg": round(rao.theta_e_deg, 2),
        "divergence_factor_rao": round(lam_rao, 5),
        "divergence_factor_conical_15deg": round(lam_con, 5),
        "length_diverging_rao_mm": round(rao.length_diverging_m * 1000.0, 2),
        "length_diverging_conical_mm": round(conical.length_diverging_m * 1000.0, 2),
        "yplus1_first_cell_um": round(dy_yplus1_um, 3),
        "cad_csv": "results/rao_bell_contour_cad.csv",
    }
    (OUT_DIR / "saved_nozzle_geometry_summary.json").write_text(json.dumps(handoff, indent=2), encoding="utf-8")

    print("=== Contour Geometry (from P2 saved_rocket_specs_for_projects3_and_4.json) ===")
    print(f"15° Conical L_div : {conical.length_diverging_m*1000:.2f} mm (lambda={lam_con:.4f})")
    print(f"Rao 80% Bell L_div: {rao.length_diverging_m*1000:.2f} mm (θn={rao.theta_n_deg:.2f}°, θe={rao.theta_e_deg:.2f}°, lambda={lam_rao:.4f})")
    print(f"2D MoC Exit Mach  : {moc.exit_mach:.3f} (θ_max={moc.theta_max_deg:.2f}°)")
    print(f"Target y+=1 cell  : {dy_yplus1_um:.2f} µm (at throat)")
    print("\n=== Flow Regime Summary ===")
    print(df_sum.to_string(index=False))
    print("\n=== 3-Level Quasi-1D Euler CFD Mesh Independence ===")
    print(df_mesh.to_string(index=False))


if __name__ == "__main__":
    main()
