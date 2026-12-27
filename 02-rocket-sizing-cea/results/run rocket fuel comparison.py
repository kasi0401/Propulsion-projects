"""Run propellant trade study, size 5 kN @ 30 bar engine, and export saved_rocket_specs_for_projects3_and_4.json."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rocket_sizing import (
    PROPELLANT_PAIRS,
    available_backend,
    compute_nozzle_performance,
    estimate_transport_properties,
    rocketcea_compare,
    size_thrust_chamber,
)

OUT_DIR = Path(__file__).parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PC_PA = 30.0e5  # 30 bar chamber pressure
P_AMB_PA = 101325.0  # Sea-level ambient
TARGET_THRUST_N = 5000.0  # 5 kN sea-level engine
DESIGN_PROP_KEY = "LOX/CH4"
DESIGN_OF = 3.0  # Slightly fuel-rich for cooler walls & high Isp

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
    sweeps = {}
    for key, pair in PROPELLANT_PAIRS.items():
        ofs = np.linspace(pair.of_min, pair.of_max, 25)
        results = [compute_nozzle_performance(pair, float(r), PC_PA, P_AMB_PA) for r in ofs]
        sweeps[key] = (ofs, results)

    # 1. Multi-panel propellant trade study
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.6))
    fig.suptitle(
        "Liquid Propellant Trade Study — Gibbs Equilibrium (Pc = 30 bar, Sea-Level Ideal Expansion)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )

    for key, pair in PROPELLANT_PAIRS.items():
        ofs, res = sweeps[key]
        tc = [r.chamber_tc_k for r in res]
        cstar = [r.c_star_m_s for r in res]
        isp_s = [r.isp_sl_shifting_s for r in res]
        isp_f = [r.isp_sl_frozen_s for r in res]
        mw = [r.molar_mass_kg_mol * 1000.0 for r in res]

        axes[0, 0].plot(ofs, tc, lw=2.2, color=pair.color, label=pair.label)
        axes[0, 1].plot(ofs, cstar, lw=2.2, color=pair.color, label=pair.label)
        axes[1, 0].plot(ofs, isp_s, lw=2.2, color=pair.color, label=f"{pair.label} (Shift)")
        axes[1, 0].plot(ofs, isp_f, "--", lw=1.4, color=pair.color, alpha=0.75)
        axes[1, 1].plot(ofs, mw, lw=2.2, color=pair.color, label=pair.label)

    axes[0, 0].set_ylabel("Chamber Temp, T_c  [K]")
    axes[0, 0].set_xlabel("O/F Mass Ratio")
    axes[0, 0].set_title("Adiabatic Combustion Temperature")
    axes[0, 0].legend(fontsize=8.5)

    axes[0, 1].set_ylabel("Characteristic Velocity, c*  [m/s]")
    axes[0, 1].set_xlabel("O/F Mass Ratio")
    axes[0, 1].set_title("Characteristic Velocity (c*)")

    axes[1, 0].set_ylabel("Sea-Level Isp  [s]")
    axes[1, 0].set_xlabel("O/F Mass Ratio")
    axes[1, 0].set_title("Specific Impulse (Solid: Shifting, Dashed: Frozen)")
    axes[1, 0].legend(fontsize=7.8, loc="lower right")

    axes[1, 1].set_ylabel("Product Molar Mass, M  [g/mol]")
    axes[1, 1].set_xlabel("O/F Mass Ratio")
    axes[1, 1].set_title("Chamber Gas Molecular Weight")

    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(OUT_DIR / "isp_cstar_tc_vs_of.png")
    plt.close(fig)

    # 2. Bulk Density vs. Peak Isp trade-off
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.6))
    labels, peak_isps, peak_rhos, dens_isps, colors, opt_ofs = [], [], [], [], [], []
    for key, pair in PROPELLANT_PAIRS.items():
        ofs, res = sweeps[key]
        best_r = max(res, key=lambda x: x.isp_sl_shifting_s)
        labels.append(pair.label)
        peak_isps.append(best_r.isp_sl_shifting_s)
        peak_rhos.append(best_r.bulk_density_kg_m3)
        dens_isps.append(best_r.density_isp_s_kg_m3 / 1000.0)  # s*kg/L
        colors.append(pair.color)
        opt_ofs.append(best_r.of_ratio)

    x_idx = np.arange(len(labels))
    bars1 = ax1.bar(x_idx, peak_isps, color=colors, width=0.58)
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels([f"{l}\n(O/F={o:.2f})" for l, o in zip(labels, opt_ofs)], fontsize=8.8)
    ax1.set_ylabel("Peak Shifting SL Isp  [s]")
    ax1.set_title("Mass-Specific Impulse (Upper-Stage Bias)")
    ax1.set_ylim(200, 315)
    for b in bars1:
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{b.get_height():.1f} s", ha="center", fontsize=8.8, fontweight="bold")

    bars2 = ax2.bar(x_idx, dens_isps, color=colors, width=0.58)
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels([f"{l}\n(ρ={r:.0f} kg/m³)" for l, r in zip(labels, peak_rhos)], fontsize=8.8)
    ax2.set_ylabel("Density Isp  [s · kg/L]")
    ax2.set_title("Density-Specific Impulse (Booster Tank Bias)")
    ax2.set_ylim(180, 355)
    for b in bars2:
        ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 3.5, f"{b.get_height():.1f}", ha="center", fontsize=8.8, fontweight="bold")

    fig.suptitle("Peak Isp vs. Density-Isp Trade-Off (Pc = 30 bar, Sea Level)", fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "density_isp_tradeoff.png")
    plt.close(fig)

    # 3. Species mole fractions for selected LOX/CH4
    ofs_m, res_m = sweeps[DESIGN_PROP_KEY]
    species_to_plot = ["CO", "CO2", "H2O", "H2", "OH", "O2", "H", "O"]
    fig, ax = plt.subplots(figsize=(8.8, 5.1))
    palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f"]
    for sp, col in zip(species_to_plot, palette):
        vals = [r.chamber_eq.mole_fractions[sp] for r in res_m]
        ax.plot(ofs_m, vals, lw=2.0, color=col, label=sp)
    ax.axvline(DESIGN_OF, color="#222222", ls="--", lw=1.3, label=f"Selected O/F = {DESIGN_OF:.1f}")
    ax.set_xlabel("O/F Mass Ratio")
    ax.set_ylabel("Chamber Mole Fraction")
    ax.set_title("LOX / LCH4 Equilibrium Chamber Composition (Pc = 30 bar)")
    ax.set_ylim(0, 0.59)
    ax.legend(ncol=3, fontsize=8.5, loc="upper right", framealpha=0.95)
    fig.savefig(OUT_DIR / "equilibrium_species_lox_ch4.png")
    plt.close(fig)

    # 4. Validation parity CSV against published NASA CEA reference (plus live rocketcea if installed)
    parity_rows = []
    for key, pair in PROPELLANT_PAIRS.items():
        perf = compute_nozzle_performance(pair, pair.cea_ref_of, PC_PA, P_AMB_PA)
        live = rocketcea_compare(pair.oxidizer.cea_name, "CH4" if key == "LOX/CH4" else "RP-1", 30.0, pair.cea_ref_of)
        ref_tc = live["tc_k"] if live else pair.cea_ref_tc_k
        ref_cs = live["cstar_m_s"] if live else pair.cea_ref_cstar_m_s
        ref_isp = live["isp_sl_s"] if live else pair.cea_ref_isp_sl_s
        parity_rows.append(
            {
                "Propellant": key,
                "OF_Ratio": pair.cea_ref_of,
                "Ref_Source": "live-rocketcea" if live else "NASA-CEA-pub",
                "Tc_Sim_K": round(perf.chamber_tc_k, 1),
                "Tc_Ref_K": round(ref_tc, 1),
                "Tc_Err_pct": round(abs(perf.chamber_tc_k - ref_tc) / ref_tc * 100.0, 2),
                "Cstar_Sim_ms": round(perf.c_star_m_s, 1),
                "Cstar_Ref_ms": round(ref_cs, 1),
                "Cstar_Err_pct": round(abs(perf.c_star_m_s - ref_cs) / ref_cs * 100.0, 2),
                "Isp_Shift_Sim_s": round(perf.isp_sl_shifting_s, 2),
                "Isp_Ref_s": round(ref_isp, 2),
                "Isp_Err_pct": round(abs(perf.isp_sl_shifting_s - ref_isp) / ref_isp * 100.0, 2),
            }
        )
    df_parity = pd.DataFrame(parity_rows)
    df_parity.to_csv(OUT_DIR / "validation_cea_parity.csv", index=False)

    # 5. Size the baseline 5 kN @ 30 bar LOX/CH4 engine (O/F = 3.0)
    sel_pair = PROPELLANT_PAIRS[DESIGN_PROP_KEY]
    sel_perf = compute_nozzle_performance(sel_pair, DESIGN_OF, PC_PA, P_AMB_PA)
    sel_size = size_thrust_chamber(
        sel_perf,
        thrust_n=TARGET_THRUST_N,
        l_star_m=sel_pair.l_star_m,
        contraction_ratio=4.0,
        eta_cstar=0.96,
        eta_cf=0.97,
    )
    transport = estimate_transport_properties(sel_perf.chamber_eq)

    summary_df = pd.DataFrame(
        [
            {"Parameter": "Propellant", "Value": sel_pair.label, "Unit": "-"},
            {"Parameter": "Target SL Thrust", "Value": sel_size.thrust_n, "Unit": "N"},
            {"Parameter": "Chamber Pressure Pc", "Value": sel_size.pc_pa / 1e5, "Unit": "bar"},
            {"Parameter": "O/F Ratio", "Value": sel_size.of_ratio, "Unit": "kg/kg"},
            {"Parameter": "Chamber Temp Tc", "Value": round(sel_perf.chamber_tc_k, 1), "Unit": "K"},
            {"Parameter": "Gamma (frozen)", "Value": round(sel_perf.gamma_frozen, 4), "Unit": "-"},
            {"Parameter": "Molar Mass M", "Value": round(sel_perf.molar_mass_kg_mol * 1000.0, 3), "Unit": "g/mol"},
            {"Parameter": "c* ideal / delivered", "Value": f"{sel_perf.c_star_m_s:.1f} / {sel_size.c_star_delivered_m_s:.1f}", "Unit": "m/s"},
            {"Parameter": "Isp SL shift / delivered", "Value": f"{sel_perf.isp_sl_shifting_s:.2f} / {sel_size.isp_delivered_s:.2f}", "Unit": "s"},
            {"Parameter": "Total Mass Flow", "Value": round(sel_size.mdot_total_kg_s, 4), "Unit": "kg/s"},
            {"Parameter": "Oxidizer / Fuel Flow", "Value": f"{sel_size.mdot_ox_kg_s:.4f} / {sel_size.mdot_fuel_kg_s:.4f}", "Unit": "kg/s"},
            {"Parameter": "Throat Diameter Dt", "Value": round(sel_size.throat_diameter_m * 1000.0, 2), "Unit": "mm"},
            {"Parameter": "Exit Diameter De", "Value": round(sel_size.exit_diameter_m * 1000.0, 2), "Unit": "mm"},
            {"Parameter": "Expansion Ratio (Ae/At)", "Value": round(sel_size.expansion_ratio, 3), "Unit": "-"},
            {"Parameter": "Chamber Diameter Dc", "Value": round(sel_size.chamber_diameter_m * 1000.0, 2), "Unit": "mm"},
            {"Parameter": "Chamber Cyl. Length Lc", "Value": round(sel_size.chamber_length_m * 1000.0, 2), "Unit": "mm"},
            {"Parameter": "Characteristic Length L*", "Value": sel_size.l_star_m, "Unit": "m"},
            {"Parameter": "Viscosity mu (chamber)", "Value": f"{transport['viscosity_pa_s']:.3e}", "Unit": "Pa*s"},
            {"Parameter": "Prandtl Number (chamber)", "Value": round(transport["prandtl"], 4), "Unit": "-"},
        ]
    )
    summary_df.to_csv(OUT_DIR / "sizing_summary.csv", index=False)

    # Export canonical JSON consumed by Projects 3 (Nozzle CFD) and 4 (Regen Cooling CHT)
    design_spec = {
        "source_project": "02-rocket-sizing-cea",
        "solver_backend": available_backend(),
        "propellant": DESIGN_PROP_KEY,
        "of_ratio": DESIGN_OF,
        "thrust_n": TARGET_THRUST_N,
        "pc_pa": PC_PA,
        "p_ambient_pa": P_AMB_PA,
        "chamber_gas": {
            "tc_k": round(sel_perf.chamber_tc_k, 2),
            "gamma": round(sel_perf.gamma_frozen, 5),
            "molar_mass_kg_mol": round(sel_perf.molar_mass_kg_mol, 6),
            "r_specific_j_kg_k": round(sel_perf.chamber_eq.r_specific_j_kg_k, 2),
            "cp_j_kg_k": round(sel_perf.chamber_eq.cp_j_kg_k, 2),
            "viscosity_pa_s": transport["viscosity_pa_s"],
            "prandtl": round(transport["prandtl"], 5),
            "thermal_conductivity_w_m_k": round(transport["thermal_conductivity_w_m_k"], 5),
        },
        "performance": {
            "c_star_ideal_m_s": round(sel_perf.c_star_m_s, 2),
            "c_star_delivered_m_s": round(sel_size.c_star_delivered_m_s, 2),
            "cf_shifting_ideal": round(sel_perf.cf_shifting, 4),
            "cf_delivered": round(sel_size.cf_delivered, 4),
            "isp_sl_frozen_s": round(sel_perf.isp_sl_frozen_s, 2),
            "isp_sl_shifting_s": round(sel_perf.isp_sl_shifting_s, 2),
            "isp_delivered_s": round(sel_size.isp_delivered_s, 2),
            "isp_vac_frozen_s": round(sel_perf.isp_vac_frozen_s, 2),
            "eta_cstar": sel_size.eta_cstar,
            "eta_cf": sel_size.eta_cf,
        },
        "mass_flow": {
            "total_kg_s": round(sel_size.mdot_total_kg_s, 5),
            "ox_kg_s": round(sel_size.mdot_ox_kg_s, 5),
            "fuel_kg_s": round(sel_size.mdot_fuel_kg_s, 5),
        },
        "geometry": {
            "throat_area_m2": sel_size.throat_area_m2,
            "throat_diameter_m": round(sel_size.throat_diameter_m, 6),
            "exit_area_m2": sel_size.exit_area_m2,
            "exit_diameter_m": round(sel_size.exit_diameter_m, 6),
            "expansion_ratio": round(sel_size.expansion_ratio, 4),
            "contraction_ratio": sel_size.contraction_ratio,
            "chamber_diameter_m": round(sel_size.chamber_diameter_m, 6),
            "chamber_length_m": round(sel_size.chamber_length_m, 6),
            "chamber_volume_m3": sel_size.chamber_volume_m3,
            "l_star_m": sel_size.l_star_m,
            "converging_half_angle_deg": 35.0,
        },
    }
    (OUT_DIR / "saved_rocket_specs_for_projects3_and_4.json").write_text(json.dumps(design_spec, indent=2), encoding="utf-8")

    print(f"=== Backend: {available_backend()} ===")
    print("\n=== Validation Parity vs. NASA CEA ===")
    print(df_parity.to_string(index=False))
    print("\n=== Selected 5 kN @ 30 bar Engine Sizing (LOX/LCH4, O/F=3.0) ===")
    print(summary_df.to_string(index=False))
    print(f"\nSaved all outputs + saved_rocket_specs_for_projects3_and_4.json to: {OUT_DIR}")


if __name__ == "__main__":
    main()
