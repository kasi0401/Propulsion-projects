"""Project 4 runner: chains P2 saved_rocket_specs_for_projects3_and_4.json + P3 Rao contour -> regen cooling analysis."""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from regen_cooling import (
    ALLOYS,
    COOLANT_LCH4,
    ChannelGeometry,
    solve_regen_cooling_1d,
    solve_throat_rib_2d,
)

ROOT = Path(__file__).parent
SPEC_PATH = ROOT.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
CONTOUR_PATH = ROOT.parent / "03-de-laval-nozzle-cfd" / "results" / "rao_bell_contour_cad.csv"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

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
    contour_df = pd.read_csv(CONTOUR_PATH)
    x_m = contour_df["x_m"].to_numpy()
    r_m = contour_df["y_m"].to_numpy()

    # Rev-1 naive baseline (oversized channels -> slow coolant -> OVERHEAT!)
    rev1_geom = ChannelGeometry(
        n_channels=36,
        wall_thickness_m=0.0012,
        channel_height_m=0.0030,
        rib_thickness_m=0.0015,
    )
    # Rev-2 optimized high-velocity channels (48 narrow low-height channels!)
    base_geom = ChannelGeometry(
        n_channels=48,
        wall_thickness_m=0.0008,
        channel_height_m=0.0010,
        rib_thickness_m=0.0010,
    )

    rev1_cu = solve_regen_cooling_1d(x_m, r_m, spec, ALLOYS["CuCrZr"], COOLANT_LCH4, rev1_geom)
    # 1. Run all 3 alloys on the Rev-2 optimized geometry
    results_1d = {
        name: solve_regen_cooling_1d(x_m, r_m, spec, alloy, COOLANT_LCH4, base_geom)
        for name, alloy in ALLOYS.items()
    }

    # 2. Plot 1: Axial Heat Flux + Wall & Coolant Temperatures (CuCrZr baseline vs Inconel 718)
    cu = results_1d["CuCrZr"]
    inc = results_1d["Inconel 718"]
    grc = results_1d["GRCop-42"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.6, 7.6), sharex=True)
    ax1.plot(cu.x_m * 1000, cu.q_flux_mw_m2, "-", color="#0b6e99", lw=2.3, label=f"CuCrZr (peak {cu.peak_heat_flux_mw_m2:.1f} MW/m²)")
    ax1.plot(grc.x_m * 1000, grc.q_flux_mw_m2, "--", color="#1b9e77", lw=1.9, label=f"GRCop-42 (peak {grc.peak_heat_flux_mw_m2:.1f} MW/m²)")
    ax1.plot(inc.x_m * 1000, inc.q_flux_mw_m2, "-.", color="#d95f02", lw=2.0, label=f"Inconel 718 (peak {inc.peak_heat_flux_mw_m2:.1f} MW/m²)")
    ax1.axvline(0, color="#555555", ls=":", lw=1.0, label="Throat (x = 0)")
    ax1.set_ylabel("Hot-Gas Heat Flux, q''  [MW/m²]")
    ax1.set_title("Bartz Convective Heat Flux & Wall Temperatures — Rev-2 48-Channel LCH4 Counter-Flow (50 bar)")
    ax1.legend(loc="upper right", fontsize=8.8)

    ax2.plot(inc.x_m * 1000, inc.t_wall_hot_k, "-.", color="#d95f02", lw=2.2, label=f"Inconel 718 T_wg (limit {inc.alloy.t_max_limit_k:.0f} K)")
    ax2.axhline(inc.alloy.t_max_limit_k, color="#d95f02", ls=":", lw=1.2, alpha=0.8)
    ax2.plot(grc.x_m * 1000, grc.t_wall_hot_k, "--", color="#1b9e77", lw=2.1, label=f"GRCop-42 T_wg (limit {grc.alloy.t_max_limit_k:.0f} K)")
    ax2.plot(cu.x_m * 1000, cu.t_wall_hot_k, "-", color="#0b6e99", lw=2.3, label=f"CuCrZr T_wg (limit {cu.alloy.t_max_limit_k:.0f} K)")
    ax2.axhline(cu.alloy.t_max_limit_k, color="#0b6e99", ls=":", lw=1.2, alpha=0.8)
    ax2.plot(cu.x_m * 1000, cu.t_coolant_k, "-", color="#555555", lw=1.8, label="Bulk LCH4 Coolant T_c (inlet 115 K @ exit)")
    ax2.axvline(0, color="#555555", ls=":", lw=1.0)
    ax2.set_xlabel("Axial Coordinate, x  [mm]  (Coolant enters right → flows left!)")
    ax2.set_ylabel("Temperature  [K]")
    ax2.set_ylim(80, 1780)
    ax2.legend(loc="upper right", fontsize=8.2, ncol=2)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "axial_heat_flux_and_temps.png")
    plt.close(fig)

    # 3. Wall thickness trade study (0.8 mm, 1.2 mm, 2.0 mm) for CuCrZr vs Inconel 718
    tw_mm_list = [0.8, 1.2, 2.0]
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(11.0, 4.7))
    names = list(ALLOYS.keys())
    peaks = [results_1d[n].peak_t_wall_hot_k for n in names]
    limits = [ALLOYS[n].t_max_limit_k for n in names]
    cols = [ALLOYS[n].color for n in names]
    x_pos = np.arange(len(names))
    bars = ax_a.bar(x_pos, peaks, color=cols, width=0.56, label="Peak T_wg")
    ax_a.scatter(x_pos, limits, color="#111111", marker="_", s=900, linewidths=3, zorder=5, label="Material Limit")
    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels(names)
    ax_a.set_ylabel("Peak Hot-Gas Wall Temp, T_wg  [K]")
    ax_a.set_title("Alloy Comparison (Rev-2: t_w = 0.8 mm, 48 Channels)")
    ax_a.set_ylim(0, max(peaks) * 1.25)
    for b, n in zip(bars, names):
        margin = results_1d[n].margin_to_limit_k
        tag = f"+{margin:.0f} K SAFE" if margin >= 0 else f"{margin:.0f} K OVER!"
        ax_a.text(b.get_x() + b.get_width() / 2, b.get_height() + 28, f"{b.get_height():.0f} K\n({tag})", ha="center", fontsize=8.0, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=8.5)

    for alloy_name in ("CuCrZr", "GRCop-42", "Inconel 718"):
        t_peaks = []
        for tw_mm in tw_mm_list:
            g_tw = ChannelGeometry(
                n_channels=48,
                wall_thickness_m=tw_mm / 1000.0,
                channel_height_m=0.0010,
                rib_thickness_m=0.0010,
            )
            r_tw = solve_regen_cooling_1d(x_m, r_m, spec, ALLOYS[alloy_name], COOLANT_LCH4, g_tw)
            t_peaks.append(r_tw.peak_t_wall_hot_k)
        ax_b.plot(tw_mm_list, t_peaks, "-o", color=ALLOYS[alloy_name].color, lw=2.2, ms=6, label=alloy_name)
    ax_b.set_xlabel("Inner Liner Wall Thickness, t_w  [mm]")
    ax_b.set_ylabel("Peak Hot-Gas Wall Temp, T_wg  [K]")
    ax_b.set_title("Why Thicker Walls Overheat Faster!")
    ax_b.legend(fontsize=8.8)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "material_trade_comparison.png")
    plt.close(fig)

    # 4. 2D Throat Cross-Section Conduction (CuCrZr vs Inconel 718 — shows rib fin effect!)
    i_t = int(np.argmin(r_m))
    r_t = float(r_m[i_t])
    w_ch_throat = 2.0 * math.pi * (r_t + base_geom.wall_thickness_m) / base_geom.n_channels - base_geom.rib_thickness_m

    t2d_cu = solve_throat_rib_2d(
        ALLOYS["CuCrZr"], base_geom.wall_thickness_m, w_ch_throat,
        base_geom.channel_height_m, base_geom.rib_thickness_m, 0.0020,
        float(cu.h_gas_w_m2k[i_t]), float(cu.t_aw_k[i_t]),
        float(cu.h_cool_w_m2k[i_t]), float(cu.t_coolant_k[i_t]),
    )
    t2d_in = solve_throat_rib_2d(
        ALLOYS["Inconel 718"], base_geom.wall_thickness_m, w_ch_throat,
        base_geom.channel_height_m, base_geom.rib_thickness_m, 0.0020,
        float(inc.h_gas_w_m2k[i_t]), float(inc.t_aw_k[i_t]),
        float(inc.h_cool_w_m2k[i_t]), float(inc.t_coolant_k[i_t]),
    )

    fig, (ax_c, ax_i) = plt.subplots(1, 2, figsize=(11.2, 5.2))
    for ax, t2d, title_extra in [
        (ax_c, t2d_cu, f"Max {t2d_cu.t_max_hot_k:.0f} K (Limit 850 K)"),
        (ax_i, t2d_in, f"Max {t2d_in.t_max_hot_k:.0f} K (Limit 1000 K)"),
    ]:
        # Mirror across y = 0 to display full channel + flanking half-ribs!
        y_neg = -t2d.y_mm[::-1]
        y_full = np.concatenate([y_neg, t2d.y_mm])
        t_full = np.hstack([t2d.temp_k[:, ::-1], t2d.temp_k])
        cm = ax.pcolormesh(y_full, t2d.z_mm, t_full, shading="auto", cmap="inferno")
        cbar = fig.colorbar(cm, ax=ax, label="Temperature [K]")
        ax.set_facecolor("#d9eef7")  # Light blue shows liquid methane inside channel!
        ax.set_xlabel("Circumferential Position, y  [mm]")
        ax.set_ylabel("Radial Depth from Hot Gas Face, z  [mm]")
        ax.set_title(f"{t2d.alloy.name} Throat Slice\n{title_extra}")
        ax.text(0.0, 1.30, "LCH4\nCoolant", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#074f6e")
    fig.suptitle("2D Finite-Volume Throat Cross-Section — Rib Fin Effect & Wall Thermal Gradient", fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "throat_2d_cross_section_temp.png")
    plt.close(fig)

    # 5. Summary CSV & saved_cooling_channel_numbers.json
    rows = []
    for name, res in results_1d.items():
        rows.append(
            {
                "Alloy": name,
                "k_W_mK": res.alloy.k_w_m_k,
                "T_limit_K": res.alloy.t_max_limit_k,
                "Peak_q_MW_m2": round(res.peak_heat_flux_mw_m2, 2),
                "Peak_Twg_1D_K": round(res.peak_t_wall_hot_k, 1),
                "Margin_K": round(res.margin_to_limit_k, 1),
                "Status": "SAFE" if res.margin_to_limit_k >= 0 else "OVERHEAT",
                "Coolant_dT_K": round(res.coolant_delta_t_k, 1),
                "Coolant_dP_bar": round(res.coolant_delta_p_bar, 2),
                "Total_Heat_kW": round(res.q_total_kw, 1),
                "EB_Err_pct": round(res.energy_balance_error_pct, 4),
            }
        )
    df_sum = pd.DataFrame(rows)
    df_sum.to_csv(OUT_DIR / "material_trade_summary.csv", index=False)

    cooling_spec = {
        "source_project": "04-regen-cooling-cht",
        "coolant": COOLANT_LCH4.name,
        "n_channels": base_geom.n_channels,
        "wall_thickness_mm": base_geom.wall_thickness_m * 1000.0,
        "channel_height_mm": base_geom.channel_height_m * 1000.0,
        "rib_thickness_mm": base_geom.rib_thickness_m * 1000.0,
        "throat_channel_width_mm": round(w_ch_throat * 1000.0, 3),
        "throat_hg_w_m2k": round(float(cu.h_gas_w_m2k[i_t]), 1),
        "throat_t_aw_k": round(float(cu.t_aw_k[i_t]), 1),
        "throat_hc_w_m2k": round(float(cu.h_cool_w_m2k[i_t]), 1),
        "throat_t_cool_k": round(float(cu.t_coolant_k[i_t]), 2),
        "throat_v_cool_m_s": round(float(cu.velocity_coolant_m_s[i_t]), 2),
        "selected_alloy": "CuCrZr",
        "t2d_cucrzr_max_k": round(t2d_cu.t_max_hot_k, 1),
        "t2d_inconel_max_k": round(t2d_in.t_max_hot_k, 1),
        "t2d_cucrzr_eb_err_pct": round(t2d_cu.energy_balance_err_pct, 5),
    }
    (OUT_DIR / "saved_cooling_channel_numbers.json").write_text(json.dumps(cooling_spec, indent=2), encoding="utf-8")

    print(f"Rev-1 Naive CuCrZr (36 ch, h=3.0 mm, t_w=1.2 mm): Peak Twg={rev1_cu.peak_t_wall_hot_k:.1f} K (dP={rev1_cu.coolant_delta_p_bar:.2f} bar, OVERHEAT!)")
    print("=== Rev-2 Optimized 1D Material Trade Study (48 ch, h=1.0 mm, t_w=0.8 mm) ===")
    print(df_sum.to_string(index=False))
    print("\n=== 2D Throat Cross-Section Conduction ===")
    print(f"Throat channel width : {w_ch_throat*1000:.2f} mm | h_g={cu.h_gas_w_m2k[i_t]:.0f} W/m²K | h_c={cu.h_cool_w_m2k[i_t]:.0f} W/m²K | T_cool={cu.t_coolant_k[i_t]:.1f} K")
    print(f"CuCrZr 2D Peak Twg   : {t2d_cu.t_max_hot_k:.1f} K (EB err {t2d_cu.energy_balance_err_pct:.4f}%)")
    print(f"Inconel 2D Peak Twg  : {t2d_in.t_max_hot_k:.1f} K (EB err {t2d_in.energy_balance_err_pct:.4f}%)")


if __name__ == "__main__":
    main()
