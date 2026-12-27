"""Project 5 main script: reads P1 JSON, builds 3D blade STL, runs aero-structural study & exports VTK."""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import pandas as pd

from blade_study import (
    BLADE_ALLOYS,
    build_twisted_blade_stl,
    compute_blade_stresses,
    design_hpc_stage1_rotor,
)

ROOT = Path(__file__).parent
P1_JSON = ROOT.parent / "01-gas-turbine-cycle-sim" / "results" / "saved_jet_engine_numbers_for_project5.json"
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


def export_blade_stress_vtk(rings, stress_res, out_vtk: Path) -> None:
    """Export 3D twisted rotor blade surface colored by spanwise total stress [MPa] for ParaView."""
    n_rad = len(rings)
    n_ring = len(rings[0])
    points = np.vstack(rings)  # (n_rad * n_ring, 3)

    quads = []
    quad_stress = []
    for k in range(n_rad - 1):
        s_avg = 0.5 * (stress_res.sigma_total_mpa[k] + stress_res.sigma_total_mpa[k + 1])
        for i in range(n_ring):
            inext = (i + 1) % n_ring
            p0 = k * n_ring + i
            p1 = k * n_ring + inext
            p2 = (k + 1) * n_ring + inext
            p3 = (k + 1) * n_ring + i
            quads.append((p0, p1, p2, p3))
            quad_stress.append(float(s_avg))

    lines = [
        "# vtk DataFile Version 3.0",
        f"3D Axial Compressor Rotor Blade Stress ({stress_res.alloy.name})",
        "ASCII",
        "DATASET POLYDATA",
        f"POINTS {len(points)} float",
    ]
    for p in points:
        lines.append(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f}")

    lines.append(f"POLYGONS {len(quads)} {len(quads) * 5}")
    for q in quads:
        lines.append(f"4 {q[0]} {q[1]} {q[2]} {q[3]}")

    lines.append(f"CELL_DATA {len(quads)}")
    lines.append("SCALARS Total_Stress_MPa float 1")
    lines.append("LOOKUP_TABLE default")
    lines.extend([f"{v:.2f}" for v in quad_stress])
    out_vtk.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    p1_spec = json.loads(P1_JSON.read_text(encoding="utf-8"))
    rotor = design_hpc_stage1_rotor(p1_spec)

    # 1. Build real watertight 3D twisted rotor blade CAD (.STL)
    stl_path = OUT_DIR / "twisted_compressor_blade_3d.stl"
    tris, rings = build_twisted_blade_stl(rotor, stl_path, n_half=24)

    # 2. Compute stresses for all 3 alloys
    stresses = {name: compute_blade_stresses(rotor, alloy) for name, alloy in BLADE_ALLOYS.items()}
    ti = stresses["Ti-6Al-4V"]

    # Export ParaView 3D glowing stress blade (.vtk)
    export_blade_stress_vtk(rings, ti, OUT_DIR / "blade_3d_stress_ti6al4v.vtk")

    # 3. Plot 1: 3D Twisted Blade CAD + Stacked Hub/Mid/Tip Airfoils + Velocity Triangle
    fig = plt.figure(figsize=(15.0, 5.0))
    fig.suptitle(
        f"HPC Stage-1 Rotor Blade (from P1 St.13 | PR={rotor.stage_pr:.3f}, {int(rotor.rpm)} RPM, {rotor.n_blades} Blades, Solidity={rotor.midspan_solidity:.2f})",
        fontsize=12.0,
        fontweight="bold",
        y=1.01,
    )

    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    verts_mm = [[p * 1000.0 for p in tri] for tri in tris]
    poly = Poly3DCollection(verts_mm, facecolors="#6fa3c7", edgecolors="#1e3c52", linewidths=0.14, alpha=0.95)
    ax1.add_collection3d(poly)
    ax1.set_xlim(-35, 35)
    ax1.set_ylim(-35, 35)
    ax1.set_zlim(175, 285)
    ax1.view_init(elev=22, azim=-50)
    ax1.set_xlabel("Axial X [mm]")
    ax1.set_ylabel("Tang. Y [mm]")
    ax1.set_zlabel("Radius Z [mm]")
    ax1.set_title("Watertight 3D Twisted Blade (.STL)")

    ax2 = fig.add_subplot(1, 3, 2)
    for idx, col, lbl in [(0, "#d95f02", "Hub (r=180 mm)"), (4, "#0b6e99", "Mid (r=230 mm)"), (-1, "#1b9e77", "Tip (r=280 mm)")]:
        st = rotor.stations[idx]
        ring = rings[idx] * 1000.0
        ax2.plot(ring[:, 0], ring[:, 1], lw=2.1, color=col, label=f"{lbl}, stagger={st.stagger_deg:.1f}°")
    ax2.set_aspect("equal")
    ax2.set_xlabel("Axial X [mm]")
    ax2.set_ylabel("Tangential Y [mm]")
    ax2.set_title("Free-Vortex Blade Twist (Hub → Tip)")
    ax2.legend(fontsize=8.0, loc="best")

    # Mid-span velocity triangle (W1, V1, U, W2, V2)
    ax3 = fig.add_subplot(1, 3, 3)
    sm = rotor.stations[4]
    vx = rotor.axial_velocity_m_s
    u = sm.blade_speed_u_m_s
    vth2 = sm.v_theta2_m_s
    ax3.arrow(0, 0, vx, 0, head_width=8, head_length=8, fc="#111111", ec="#111111", length_includes_head=True, lw=1.8, label=f"V1 = {vx:.0f} m/s")
    ax3.arrow(0, 0, vx, u, head_width=8, head_length=8, fc="#0b6e99", ec="#0b6e99", length_includes_head=True, lw=1.8, label=f"W1 = {sm.w1_m_s:.0f} m/s (M={sm.rel_mach_inlet:.2f})")
    ax3.arrow(vx, 0, 0, u, head_width=8, head_length=8, fc="#888888", ec="#888888", length_includes_head=True, lw=1.4, ls="--", label=f"U = {u:.0f} m/s")
    ax3.arrow(0, 0, vx, u - vth2, head_width=8, head_length=8, fc="#d95f02", ec="#d95f02", length_includes_head=True, lw=1.8, label=f"W2 = {sm.w2_m_s:.0f} m/s")
    ax3.arrow(0, 0, vx, -vth2, head_width=8, head_length=8, fc="#1b9e77", ec="#1b9e77", length_includes_head=True, lw=1.8, label=f"V2 (swirl={vth2:.0f} m/s)")
    ax3.set_xlim(-15, vx + 45)
    ax3.set_ylim(-vth2 - 45, u + 40)
    ax3.set_xlabel("Axial Velocity [m/s]")
    ax3.set_ylabel("Tangential Velocity [m/s]")
    ax3.set_title("Mid-Span Velocity Triangles (Euler Work)")
    ax3.legend(fontsize=7.6, loc="upper left")

    fig.tight_layout(w_pad=2.2)
    fig.savefig(OUT_DIR / "blade_3d_twist_and_velocity_triangles.png")
    plt.close(fig)

    # 4. Plot 2: Stress Decomposition along Span + Material Safety Factor Comparison
    fig, (ax_s, ax_m) = plt.subplots(1, 2, figsize=(11.4, 4.9))
    span_pct = (ti.radii_m - rotor.r_hub_m) / (rotor.r_tip_m - rotor.r_hub_m) * 100.0
    ax_s.plot(span_pct, ti.sigma_total_mpa, "-", color="#111111", lw=2.4, label=f"Total Root = {ti.root_total_mpa:.1f} MPa")
    ax_s.plot(span_pct, ti.sigma_cf_mpa, "--", color="#0b6e99", lw=2.0, label=f"Centrifugal Pull ({ti.sigma_cf_mpa[0]:.1f} MPa)")
    ax_s.plot(span_pct, ti.sigma_bend_mpa, "-.", color="#d95f02", lw=2.0, label=f"Aero Bending ({ti.sigma_bend_mpa[0]:.1f} MPa)")
    ax_s.scatter([0], [ti.sigma_cf_root_hand_mpa], color="#1b9e77", s=70, zorder=6, label=f"Hand-Calc CF ({ti.sigma_cf_root_hand_mpa:.1f} MPa)")
    ax_s.set_xlabel("Blade Span [%]  (0% = Root, 100% = Tip)")
    ax_s.set_ylabel("Tensile Stress [MPa]")
    ax_s.set_title("Ti-6Al-4V Spanwise Stress Decomposition (12,000 RPM)")
    ax_s.legend(fontsize=8.2, loc="upper right")

    names = list(BLADE_ALLOYS.keys())
    sfs = [stresses[n].safety_factor for n in names]
    cols = [BLADE_ALLOYS[n].color for n in names]
    bars = ax_m.bar(np.arange(len(names)), sfs, color=cols, width=0.56)
    ax_m.axhline(1.5, color="#111111", ls="--", lw=1.6, label="Design Min SF = 1.5")
    for b, n in zip(bars, names):
        r = stresses[n]
        ax_m.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.12, f"SF = {r.safety_factor:.2f}\n({r.root_total_mpa:.0f} MPa)", ha="center", fontsize=8.4, fontweight="bold")
    ax_m.set_xticks(np.arange(len(names)))
    ax_m.set_xticklabels(names)
    ax_m.set_ylabel("Safety Factor vs. Yield Strength")
    ax_m.set_ylim(0, max(sfs) * 1.25)
    ax_m.set_title("Blade Alloy Safety Factor Comparison")
    ax_m.legend(loc="upper right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "stress_decomposition_and_alloy_sf.png")
    plt.close(fig)

    # 5. Plot 3: Campbell Diagram (Resonance Check vs Engine Orders 1E-6E & Upstream IGV!)
    rpms = np.linspace(0, 15000, 120)
    f_rev = rpms / 60.0
    # Static frequency of Ti-6Al-4V blade back-calculated from Southwell
    f0_sq = max(0.0, ti.first_bending_hz**2 - 1.73 * (rotor.rpm / 60.0) ** 2)
    f1_curve = np.sqrt(f0_sq + 1.73 * f_rev**2)

    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    ax.plot(rpms, f1_curve, "-", color="#0b6e99", lw=2.6, label=f"1st Flapwise Bending Mode ({ti.first_bending_hz:.0f} Hz @ 12k RPM)")
    for eo, col, ls in [(1, "#888888", ":"), (2, "#777777", ":"), (3, "#666666", "--"), (4, "#555555", "--"), (6, "#444444", "-.")]:
        ax.plot(rpms, eo * f_rev, ls=ls, color=col, lw=1.1, label=f"{eo}E Engine Order" if eo in (1, 3, 6) else None)
    ax.axvline(rotor.rpm, color="#d95f02", ls="--", lw=1.8, label="Design Speed (12,000 RPM)")
    ax.set_xlabel("Rotor Speed [RPM]")
    ax.set_ylabel("Frequency [Hz]")
    ax.set_ylim(0, 1600)
    ax.set_title("Campbell Diagram — Checking Blade Resonance Crossings (Ti-6Al-4V, Stage-1 HPC)")
    ax.legend(loc="upper left", fontsize=8.4)
    fig.savefig(OUT_DIR / "campbell_diagram_resonance_check.png")
    plt.close(fig)

    # 6. Save CSV summary tables & JSON
    st_rows = [
        {
            "Span": s.label,
            "r_mm": round(s.radius_m * 1000, 1),
            "U_m_s": round(s.blade_speed_u_m_s, 1),
            "beta1_deg": round(s.beta1_deg, 1),
            "beta2_deg": round(s.beta2_deg, 1),
            "stagger_deg": round(s.stagger_deg, 1),
            "camber_deg": round(s.camber_deg, 1),
            "Rel_Mach": round(s.rel_mach_inlet, 3),
            "Ti_CF_MPa": round(float(ti.sigma_cf_mpa[i]), 1),
            "Ti_Bend_MPa": round(float(ti.sigma_bend_mpa[i]), 1),
            "Ti_Total_MPa": round(float(ti.sigma_total_mpa[i]), 1),
        }
        for i, s in enumerate(rotor.stations)
    ]
    pd.DataFrame(st_rows).to_csv(OUT_DIR / "spanwise_blade_design_and_stress.csv", index=False)

    alloy_rows = [
        {
            "Alloy": n,
            "Density_kg_m3": stresses[n].alloy.density_kg_m3,
            "Blade_Mass_g": round(stresses[n].blade_mass_grams, 1),
            "Root_CF_MPa": round(float(stresses[n].sigma_cf_mpa[0]), 1),
            "Root_Bend_MPa": round(float(stresses[n].sigma_bend_mpa[0]), 1),
            "Root_Total_MPa": round(stresses[n].root_total_mpa, 1),
            "Yield_MPa": stresses[n].alloy.yield_strength_pa / 1e6,
            "Safety_Factor": round(stresses[n].safety_factor, 2),
            "Tip_Stretch_mm": round(stresses[n].tip_radial_stretch_mm, 3),
            "Mode1_Hz": round(stresses[n].first_bending_hz, 1),
        }
        for n in names
    ]
    df_a = pd.DataFrame(alloy_rows)
    df_a.to_csv(OUT_DIR / "blade_alloy_comparison.csv", index=False)

    summary = {
        "source_project": "01-gas-turbine-cycle-sim",
        "stage_pr": round(rotor.stage_pr, 4),
        "rpm": rotor.rpm,
        "n_blades": rotor.n_blades,
        "r_hub_mm": rotor.r_hub_m * 1000,
        "r_tip_mm": rotor.r_tip_m * 1000,
        "t0_inlet_k": rotor.t0_in_k,
        "p0_inlet_kpa": round(rotor.p0_in_pa / 1000, 2),
        "stage_dp_kpa": round(rotor.stations[0].pressure_rise_pa / 1000, 2),
        "midspan_w1_m_s": round(rotor.stations[4].w1_m_s, 2),
        "ti_root_total_mpa": round(ti.root_total_mpa, 1),
        "ti_hand_calc_cf_mpa": round(ti.sigma_cf_root_hand_mpa, 1),
        "ti_safety_factor": round(ti.safety_factor, 2),
        "ti_tip_stretch_mm": round(ti.tip_radial_stretch_mm, 3),
        "ti_first_bending_hz": round(ti.first_bending_hz, 1),
        "stl_triangles": len(tris),
    }
    (OUT_DIR / "saved_axial_blade_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"Wrote watertight 3D blade STL: {stl_path} ({len(tris)} triangles)")
    print(f"HPC Stage-1: PR={rotor.stage_pr:.3f}, ΔP={rotor.stations[0].pressure_rise_pa/1000:.1f} kPa, T01={rotor.t0_in_k:.1f} K, Mid W1={rotor.stations[4].w1_m_s:.1f} m/s (M={rotor.stations[4].rel_mach_inlet:.2f})")
    print(f"Ti-6Al-4V Hand-Calc CF check: {ti.sigma_cf_mpa[0]:.1f} MPa vs {ti.sigma_cf_root_hand_mpa:.1f} MPa ({abs(ti.sigma_cf_mpa[0]-ti.sigma_cf_root_hand_mpa)/ti.sigma_cf_root_hand_mpa*100:.1f}% diff)")
    print("\n=== Blade Alloy Comparison (12,000 RPM) ===")
    print(df_a.to_string(index=False))


if __name__ == "__main__":
    main()
