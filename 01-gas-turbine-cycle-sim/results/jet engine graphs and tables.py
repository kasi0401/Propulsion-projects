"""Generate parametric plots, station tables, and validation parity for Project 1."""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cycle_sim import (
    TurbofanConfig,
    TurbojetConfig,
    find_optimal_fpr,
    isa_atmosphere,
    run_turbofan,
    run_turbojet,
)
from cycle_sim.air_math_and_nozzle_speed import COLD_AIR

OUT_DIR = Path(__file__).parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "figure.dpi": 160,
        "savefig.bbox": "tight",
    }
)


def plot_turbojet_carpet() -> None:
    """TSFC vs. Specific Thrust carpet plot across OPR and TIT (Mach 0.85, 11 km)."""
    oprs = [8, 12, 16, 20, 28, 36, 44]
    tits = [1300, 1450, 1600, 1750, 1900]

    fig, ax = plt.subplots(figsize=(8.8, 5.8))
    cmap_tit = plt.cm.viridis(np.linspace(0.12, 0.90, len(tits)))

    grid_st = np.full((len(tits), len(oprs)), np.nan)
    grid_tsfc = np.full((len(tits), len(oprs)), np.nan)

    for i, tit in enumerate(tits):
        for j, opr in enumerate(oprs):
            res = run_turbojet(
                TurbojetConfig(
                    mach=0.85,
                    altitude_m=11000.0,
                    opr=float(opr),
                    tit_k=float(tit),
                )
            )
            if res.feasible:
                grid_st[i, j] = res.specific_thrust_n_s_kg
                grid_tsfc[i, j] = res.tsfc_g_kn_s

    # Constant-TIT curves
    for i, tit in enumerate(tits):
        valid = ~np.isnan(grid_st[i])
        ax.plot(
            grid_st[i, valid],
            grid_tsfc[i, valid],
            "-o",
            color=cmap_tit[i],
            lw=2.0,
            ms=4.5,
            label=f"TIT = {tit} K",
        )

    # Constant-OPR dashed curves
    for j, opr in enumerate(oprs):
        valid = ~np.isnan(grid_st[:, j])
        if np.sum(valid) >= 2:
            ax.plot(
                grid_st[valid, j],
                grid_tsfc[valid, j],
                "--",
                color="#555555",
                lw=1.0,
                alpha=0.65,
            )
            # Label top end of OPR line
            last_i = np.where(valid)[0][-1]
            dx, dy = (18, -2) if opr >= 16 else (0, 6)
            ax.annotate(
                f"OPR {opr}",
                xy=(grid_st[last_i, j], grid_tsfc[last_i, j]),
                xytext=(dx, dy),
                textcoords="offset points",
                ha="center",
                fontsize=7.8,
                color="#222222",
            )
    ax.set_xlim(right=ax.get_xlim()[1] + 22)

    ax.set_xlabel("Specific Thrust, F / m_dot_0  [N·s/kg]")
    ax.set_ylabel("TSFC  [g/(kN·s)]")
    ax.set_title("Real Turbojet Cycle Carpet Plot  (Mach 0.85, 11 km ISA)")
    ax.legend(title="Turbine Inlet Temp", frameon=True, loc="upper left")
    fig.savefig(OUT_DIR / "carpet_plot_turbojet.png")
    plt.close(fig)


def plot_turbofan_bpr_trade():
    """TSFC, specific thrust, optimal FPR, and thrust split vs. BPR (Mach 0.85, 11 km)."""
    bprs = np.linspace(0.5, 12.0, 24)
    opr = 35.0
    tit = 1600.0

    opt_tsfc = []
    opt_st = []
    opt_fpr = []
    opt_byp_frac = []
    opt_eta_p = []
    opt_eta_o = []
    valid_bprs = []

    for bpr in bprs:
        base = TurbofanConfig(
            mach=0.85,
            altitude_m=11000.0,
            bypass_ratio=float(bpr),
            fpr=1.6,
            opr=opr,
            tit_k=tit,
        )
        best = find_optimal_fpr(base, fpr_min=1.20, fpr_max=7.5, samples=220)
        if best is not None:
            valid_bprs.append(float(bpr))
            opt_tsfc.append(best.tsfc_g_kn_s)
            opt_st.append(best.specific_thrust_n_s_kg)
            opt_fpr.append(best.config.fpr)
            opt_byp_frac.append(best.bypass_thrust_fraction * 100.0)
            opt_eta_p.append(best.eta_propulsive * 100.0)
            opt_eta_o.append(best.eta_overall * 100.0)

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), sharex=True)
    fig.suptitle(
        f"Two-Spool Turbofan BPR Trade Study (Optimal FPR at Each BPR | M=0.85, 11 km, OPR={int(opr)}, TIT={int(tit)} K)",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )

    ax = axes[0, 0]
    ax.plot(valid_bprs, opt_tsfc, "-o", color="#0b6e99", lw=2.1, ms=3.5)
    ax.set_ylabel("TSFC  [g/(kN·s)]")
    ax.set_title("Fuel Consumption vs. Bypass Ratio")

    ax = axes[0, 1]
    ax.plot(valid_bprs, opt_st, "-o", color="#d95f02", lw=2.1, ms=3.5)
    ax.set_ylabel("Specific Thrust  [N·s/kg]")
    ax.set_title("Specific Thrust (Engine Size Driver)")

    ax = axes[1, 0]
    ax.plot(valid_bprs, opt_fpr, "-s", color="#1b9e77", lw=2.0, ms=3.5, label="Optimal FPR")
    ax.set_xlabel("Bypass Ratio (BPR)")
    ax.set_ylabel("Optimal Fan Pressure Ratio")
    ax.set_title("Optimal Fan Pressure Ratio")
    ax2 = ax.twinx()
    ax2.plot(valid_bprs, opt_byp_frac, "--", color="#7570b3", lw=1.8, label="Bypass Thrust %")
    ax2.set_ylabel("Bypass Thrust Share [%]", color="#7570b3")
    ax2.grid(False)
    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [l.get_label() for l in lines], loc="center right", fontsize=8.5)

    ax = axes[1, 1]
    ax.plot(valid_bprs, opt_eta_p, "-o", color="#2c7fb8", lw=2.0, ms=3.5, label="Propulsive η_p")
    ax.plot(valid_bprs, opt_eta_o, "-s", color="#c51b8a", lw=2.0, ms=3.5, label="Overall η_o")
    ax.set_xlabel("Bypass Ratio (BPR)")
    ax.set_ylabel("Efficiency [%]")
    ax.set_title("Propulsive & Overall Efficiency")
    ax.legend(loc="center right", fontsize=9)

    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(OUT_DIR / "bpr_trade_study_turbofan.png")
    plt.close(fig)

    # Return design point at BPR = 8.0 for station export & Project 5 handoff
    design_base = TurbofanConfig(
        mach=0.85, altitude_m=11000.0, bypass_ratio=8.0, fpr=1.55, opr=35.0, tit_k=1600.0
    )
    return find_optimal_fpr(design_base, fpr_min=1.20, fpr_max=3.0, samples=160)


def plot_ts_diagram(design_tf) -> None:
    """Plot T-s diagram comparing real turbojet vs. turbofan core stations."""
    tj = run_turbojet(
        TurbojetConfig(mach=0.85, altitude_m=11000.0, opr=35.0, tit_k=1600.0)
    )
    p_ref = 101325.0
    t_ref = 288.15

    def entropy_points(stations, order, gas_list):
        s_vals = []
        t_vals = []
        for idx, key in enumerate(order):
            t0, p0 = stations[key]
            g = gas_list[idx]
            s = g.cp * math.log(t0 / t_ref) - g.R * math.log(p0 / p_ref)
            s_vals.append(s)
            t_vals.append(t0)
        return np.array(s_vals), np.array(t_vals)

    order_tf = ["0", "2", "13", "3", "4", "45", "5"]
    gas_tf = [
        design_tf.config.cold_gas,
        design_tf.config.cold_gas,
        design_tf.config.cold_gas,
        design_tf.config.cold_gas,
        design_tf.config.hot_gas,
        design_tf.config.hot_gas,
        design_tf.config.hot_gas,
    ]
    s_tf, t_tf = entropy_points(design_tf.stations, order_tf, gas_tf)

    # Shift to set station 0 entropy = 0 for easy visual reading
    s0 = s_tf[0]
    s_tf -= s0

    # Ideal isentropic turbofan core curve for contrast
    order_tj = ["0", "2", "3", "4", "5"]
    gas_tj = [
        tj.config.cold_gas,
        tj.config.cold_gas,
        tj.config.cold_gas,
        tj.config.hot_gas,
        tj.config.hot_gas,
    ]
    s_tj, t_tj = entropy_points(tj.stations, order_tj, gas_tj)
    s_tj -= s_tj[0]

    fig, ax = plt.subplots(figsize=(8.6, 5.5))
    ax.plot(s_tf, t_tf, "-o", color="#0b6e99", lw=2.3, ms=6, label="Two-Spool Turbofan Core (BPR 8)")
    ax.plot(s_tj, t_tj, "--s", color="#d95f02", lw=1.9, ms=5.5, label="Single-Spool Turbojet (OPR 35)")

    label_offsets = {
        "0": (14, -18),
        "2": (-20, 42),
        "13": (24, -10),
        "3": (-42, 18),
        "4": (16, 4),
        "45": (24, 6),
        "5": (18, -8),
    }
    for label, s_val, t_val in zip(order_tf, s_tf, t_tf):
        dx, dy = label_offsets[label]
        ax.annotate(
            f"St.{label}\n({t_val:.0f} K)",
            xy=(s_val, t_val),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.8,
            color="#074f6e",
            arrowprops=dict(arrowstyle="-", color="#074f6e", lw=0.7, alpha=0.6),
        )

    ax.set_ylim(100, 1760)
    ax.set_xlim(-85, 1340)

    ax.set_xlabel("Relative Specific Entropy, s - s_0  [J/(kg·K)]")
    ax.set_ylabel("Total Temperature, T_0  [K]")
    ax.set_title("T-s Cycle Diagram — Core Stagnation Stations (M=0.85, 11 km, OPR=35, TIT=1600 K)")
    ax.legend(loc="upper left", frameon=True)
    fig.savefig(OUT_DIR / "ts_diagram.png")
    plt.close(fig)


def export_tables_and_validation(design_tf) -> None:
    """Save design-point station table, validation parity CSV, and P5 handoff JSON."""
    rows = []
    for st, (t0, p0) in design_tf.stations.items():
        rows.append(
            {
                "Station": st,
                "T0_K": round(t0, 2),
                "P0_kPa": round(p0 / 1000.0, 2),
            }
        )
    df_st = pd.DataFrame(rows)
    df_st.to_csv(OUT_DIR / "design_point_stations.csv", index=False)

    # Analytical closed-form parity table (Mattingly ideal Brayton turbojet, f -> 0)
    parity_rows = []
    for mach, alt_m, opr, tit_k in [
        (0.0, 0.0, 12.0, 1400.0),
        (0.85, 11000.0, 16.0, 1500.0),
        (1.5, 11000.0, 10.0, 1650.0),
        (2.0, 15000.0, 8.0, 1750.0),
    ]:
        res = run_turbojet(
            TurbojetConfig.ideal(
                mach=mach,
                altitude_m=alt_m,
                opr=opr,
                tit_k=tit_k,
                qr_j_kg=1.0e11,
                nozzle_type="cd_ideal",
            )
        )
        g = COLD_AIR.gamma
        atm = isa_atmosphere(alt_m, gamma=g)
        a0 = math.sqrt(g * COLD_AIR.R * atm.temperature_k)
        tau_r = 1.0 + 0.5 * (g - 1.0) * mach * mach
        tau_c = opr ** ((g - 1.0) / g)
        tau_l = tit_k / atm.temperature_k
        v9_a0_sq = (2.0 / (g - 1.0)) * (
            tau_l - tau_l / (tau_r * tau_c) - tau_r * (tau_c - 1.0)
        )
        f_exact = a0 * (math.sqrt(v9_a0_sq) - mach)
        eta_exact = 1.0 - 1.0 / (tau_r * tau_c)
        parity_rows.append(
            {
                "Case": f"M={mach}, {int(alt_m/1000)}km, OPR={int(opr)}, TIT={int(tit_k)}K",
                "Sim_Fspec_Ns_kg": round(res.specific_thrust_n_s_kg, 4),
                "Exact_Fspec_Ns_kg": round(f_exact, 4),
                "Fspec_Err_pct": round(abs(res.specific_thrust_n_s_kg - f_exact) / f_exact * 100.0, 5),
                "Sim_EtaTh": round(res.eta_thermal, 5),
                "Exact_EtaTh": round(eta_exact, 5),
                "EtaTh_Err_pct": round(abs(res.eta_thermal - eta_exact) / eta_exact * 100.0, 5),
            }
        )
    df_parity = pd.DataFrame(parity_rows)
    df_parity.to_csv(OUT_DIR / "validation_parity.csv", index=False)

    # Export handoff spec for Project 5 (Axial Compressor / Turbine Rotor)
    handoff = {
        "source_project": "01-gas-turbine-cycle-sim",
        "description": "Cruise design point for downstream Project 5 turbomachinery aero-structural study",
        "flight_condition": {"mach": 0.85, "altitude_m": 11000.0},
        "cycle_design": {
            "bypass_ratio": round(design_tf.config.bypass_ratio, 3),
            "opr": round(design_tf.config.opr, 3),
            "optimal_fpr": round(design_tf.config.fpr, 3),
            "hpc_pressure_ratio": round(design_tf.config.opr / design_tf.config.fpr, 3),
            "tit_k": round(design_tf.config.tit_k, 1),
            "specific_thrust_n_s_kg": round(design_tf.specific_thrust_n_s_kg, 2),
            "tsfc_g_kn_s": round(design_tf.tsfc_g_kn_s, 3),
            "velocity_ratio_v19_v9": round(design_tf.velocity_ratio, 3),
        },
        "stations_t0_k_p0_pa": {
            k: {"T0_K": round(v[0], 2), "P0_Pa": round(v[1], 1)}
            for k, v in design_tf.stations.items()
        },
    }
    (OUT_DIR / "saved_jet_engine_numbers_for_project5.json").write_text(json.dumps(handoff, indent=2), encoding="utf-8")

    print("=== Turbofan Design Point (BPR=8, OPR=35, TIT=1600 K, M=0.85, 11 km) ===")
    print(f"Optimal FPR        : {design_tf.config.fpr:.3f}")
    print(f"Specific Thrust    : {design_tf.specific_thrust_n_s_kg:.2f} N*s/kg")
    print(f"TSFC               : {design_tf.tsfc_g_kn_s:.3f} g/(kN*s)")
    print(f"Bypass Thrust Share: {design_tf.bypass_thrust_fraction * 100:.1f} %")
    print(f"Velocity Ratio V19/V9: {design_tf.velocity_ratio:.3f}")
    print(f"Thermal / Prop / Overall Eff: {design_tf.eta_thermal*100:.1f}% / {design_tf.eta_propulsive*100:.1f}% / {design_tf.eta_overall*100:.1f}%")
    print("\n=== Validation Parity vs. Closed-Form Textbook Equations ===")
    print(df_parity.to_string(index=False))


def main() -> None:
    plot_turbojet_carpet()
    design_tf = plot_turbofan_bpr_trade()
    plot_ts_diagram(design_tf)
    export_tables_and_validation(design_tf)
    print(f"\nSaved all plots & tables to: {OUT_DIR}")


if __name__ == "__main__":
    main()
