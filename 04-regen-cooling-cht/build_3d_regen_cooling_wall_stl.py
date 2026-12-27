"""Build watertight 3D CAD (.STL) models of the 48-channel regenerative cooling wall.

Reads exact nozzle contour from Project 3 (`rao_bell_contour_cad.csv`) and exact
Rev-2 channel dimensions from Project 4 (`saved_cooling_channel_numbers.json`):
  - 48 axial counter-flow channels wrapping chamber -> throat -> Rao 80% bell
  - Inner hot-gas liner thickness t_w = 0.8 mm
  - Radial cooling channel height h_ch = 1.0 mm
  - Solid rib thickness t_rib = 1.0 mm (arc width held constant along contour)
  - Outer closeout jacket = 1.8 mm

Exports two watertight STL models into results/:
  1. regen_cooling_wall_full_360.stl     (all 48 channels visible at both ends)
  2. regen_cooling_wall_cutaway_270.stl  (90° wedge removed to expose curving ribs/channels!)
Plus a preview render: results/regen_cooling_wall_3d_preview.png
"""

import json
import math
from pathlib import Path
from typing import List, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
CONTOUR_CSV = ROOT.parent / "03-de-laval-nozzle-cfd" / "results" / "rao_bell_contour_cad.csv"
COOLING_JSON = ROOT / "results" / "saved_cooling_channel_numbers.json"
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _tri_normal(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    n = np.cross(p2 - p1, p3 - p1)
    norm = float(np.linalg.norm(n))
    return n / norm if norm > 1e-18 else np.array([1.0, 0.0, 0.0])


def _write_stl(tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]], path: Path, name: str) -> None:
    lines = [f"solid {name}"]
    for p1, p2, p3 in tris:
        n = _tri_normal(p1, p2, p3)
        lines.append(f"  facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}")
        lines.append("    outer loop")
        for p in (p1, p2, p3):
            lines.append(f"      vertex {p[0]:.7f} {p[1]:.7f} {p[2]:.7f}")
        lines.append("    endloop")
        lines.append("  endfacet")
    lines.append(f"endsolid {name}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _quad(p00, p10, p11, p01):
    """Split quad (CCW outward) into two triangles."""
    return [(p00, p10, p11), (p00, p11, p01)]


def _pt(x: float, r: float, th: float) -> np.ndarray:
    return np.array([x, r * math.cos(th), r * math.sin(th)], dtype=float)


def build_regen_wall_mesh(
    x_m: np.ndarray,
    r_hot_m: np.ndarray,
    n_channels: int = 48,
    n_show: int = 48,
    t_w: float = 0.0008,
    h_ch: float = 0.0010,
    t_rib: float = 0.0010,
    t_close: float = 0.0018,
    n_axial: int = 28,
) -> List[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Build exact conformal watertight 3D mesh of axial cooling wall with channels."""
    idx = np.linspace(0, len(x_m) - 1, n_axial).astype(int)
    xs = x_m[idx]
    rh = r_hot_m[idx]
    r1 = rh + t_w
    r2 = r1 + h_ch
    r3 = r2 + t_close

    dth_pitch = 2.0 * math.pi / n_channels
    tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    is_full = n_show == n_channels

    def _rib_angles(i_ax: int, j_ch: int) -> Tuple[float, float, float, float]:
        """Return (th0, th_rib_end, th_ch_end) for pitch j at axial index i."""
        th0 = j_ch * dth_pitch
        th_pitch_end = th0 + dth_pitch
        # Rib angular width from physical arc width t_rib at mid-channel radius
        r_mid = 0.5 * (float(r1[i_ax]) + float(r2[i_ax]))
        dth_rib = min(0.75 * dth_pitch, t_rib / r_mid)
        th_rib_end = th0 + dth_rib
        return th0, th_rib_end, th_pitch_end, dth_rib

    def _add_end_cap(i_ax: int, flip: bool) -> None:
        """Cap inlet (flip=True, normal -X) or exit (flip=False, normal +X) annular cross-section."""
        x = float(xs[i_ax])
        for j in range(n_show):
            t0, tr, tp, _ = _rib_angles(i_ax, j)
            # Solid rib spans r_hot -> r3 across [t0, tr]
            for ra, rb in ((float(rh[i_ax]), float(r1[i_ax])), (float(r1[i_ax]), float(r2[i_ax])), (float(r2[i_ax]), float(r3[i_ax]))):
                q = [_pt(x, ra, t0), _pt(x, rb, t0), _pt(x, rb, tr), _pt(x, ra, tr)]
                tris.extend(_quad(q[0], q[3], q[2], q[1]) if flip else _quad(q[0], q[1], q[2], q[3]))
            # Open channel slice [tr, tp]: only inner liner (rh->r1) & outer jacket (r2->r3)!
            for ra, rb in ((float(rh[i_ax]), float(r1[i_ax])), (float(r2[i_ax]), float(r3[i_ax]))):
                q = [_pt(x, ra, tr), _pt(x, rb, tr), _pt(x, rb, tp), _pt(x, ra, tp)]
                tris.extend(_quad(q[0], q[3], q[2], q[1]) if flip else _quad(q[0], q[1], q[2], q[3]))

    # End caps at chamber inlet (i=0) and nozzle exit (i=-1)
    _add_end_cap(0, flip=True)
    _add_end_cap(n_axial - 1, flip=False)

    # Axial shell faces for every segment i -> i+1 and every pitch j
    for i in range(n_axial - 1):
        xa, xb = float(xs[i]), float(xs[i + 1])
        rha, rhb = float(rh[i]), float(rh[i + 1])
        r1a, r1b = float(r1[i]), float(r1[i + 1])
        r2a, r2b = float(r2[i]), float(r2[i + 1])
        r3a, r3b = float(r3[i]), float(r3[i + 1])

        for j in range(n_show):
            t0a, tra, tpa, _ = _rib_angles(i, j)
            t0b, trb, tpb, _ = _rib_angles(i + 1, j)

            # 1. Outer closeout wall (r3, outward normal +r) across both rib & channel
            tris.extend(_quad(_pt(xa, r3a, t0a), _pt(xb, r3b, t0b), _pt(xb, r3b, trb), _pt(xa, r3a, tra)))
            tris.extend(_quad(_pt(xa, r3a, tra), _pt(xb, r3b, trb), _pt(xb, r3b, tpb), _pt(xa, r3a, tpa)))

            # 2. Inner hot-gas wall (rh, outward normal -r, facing fire)
            tris.extend(_quad(_pt(xa, rha, tra), _pt(xb, rhb, trb), _pt(xb, rhb, t0b), _pt(xa, rha, t0a)))
            tris.extend(_quad(_pt(xa, rha, tpa), _pt(xb, rhb, tpb), _pt(xb, rhb, trb), _pt(xa, rha, tra)))

            # 3. Cooling channel floor (r1, facing UP into channel +r)
            tris.extend(_quad(_pt(xa, r1a, tra), _pt(xb, r1b, trb), _pt(xb, r1b, tpb), _pt(xa, r1a, tpa)))

            # 4. Cooling channel ceiling (r2, facing DOWN into channel -r)
            tris.extend(_quad(_pt(xa, r2a, tpa), _pt(xb, r2b, tpb), _pt(xb, r2b, trb), _pt(xa, r2a, tra)))

            # 5. Rib right wall facing +theta into channel (at th = tr)
            tris.extend(_quad(_pt(xa, r1a, tra), _pt(xb, r1b, trb), _pt(xb, r2b, trb), _pt(xa, r2a, tra)))

            # 6. Rib left wall facing -theta into channel (at th = tp)
            tris.extend(_quad(_pt(xa, r2a, tpa), _pt(xb, r2b, tpb), _pt(xb, r1b, tpb), _pt(xa, r1a, tpa)))

            # If cutaway model, seal the two exposed cut faces cleanly on solid ribs!
            if not is_full and j == 0:
                for ra, rb, rc, rd in ((rha, r1a, r1b, rhb), (r1a, r2a, r2b, r1b), (r2a, r3a, r3b, r2b)):
                    tris.extend(_quad(_pt(xa, ra, t0a), _pt(xa, rb, t0a), _pt(xb, rc, t0b), _pt(xb, rd, t0b)))
            if not is_full and j == n_show - 1:
                for ra, rb, rc, rd in ((rha, r1a, r1b, rhb), (r2a, r3a, r3b, r2b)):
                    tris.extend(_quad(_pt(xa, ra, tpa), _pt(xb, rd, tpb), _pt(xb, rc, tpb), _pt(xa, rb, tpa)))

    return tris


def main() -> None:
    if CONTOUR_CSV.exists():
        df = pd.read_csv(CONTOUR_CSV)
        x_m = df["x_m"].to_numpy()
        r_m = df["y_m"].to_numpy()
    else:
        p2_json = ROOT.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
        spec_p2 = json.loads(p2_json.read_text(encoding="utf-8"))
        g = spec_p2["geometry"]
        r_t = g["throat_diameter_m"] / 2.0
        r_e = g["exit_diameter_m"] / 2.0
        r_c = g["chamber_diameter_m"] / 2.0
        th_c = math.radians(g["converging_half_angle_deg"])
        eps = (r_e / r_t) ** 2
        tn = math.radians(float(np.interp(eps, [4, 5, 6, 8, 10], [21.5, 23.0, 24.5, 26.5, 28.0])))
        te = math.radians(float(np.interp(eps, [4, 5, 6, 8, 10], [14.5, 13.8, 13.2, 12.2, 11.4])))
        r_up, r_dn = 1.5 * r_t, 0.382 * r_t
        ang_up = np.linspace(-math.pi / 2 - th_c, -math.pi / 2, 25)
        xu, ru = r_up * np.cos(ang_up), (r_t + r_up) + r_up * np.sin(ang_up)
        dx_c = (r_c - ru[0]) / math.tan(th_c)
        xc_s = xu[0] - dx_c
        x_cyl = np.linspace(xc_s - 0.06, xc_s, 15, endpoint=False)
        r_cyl = np.full_like(x_cyl, r_c)
        x_cone = np.linspace(xc_s, xu[0], 12, endpoint=False)
        r_cone = r_c - (x_cone - xc_s) * math.tan(th_c)
        ang_dn = np.linspace(-math.pi / 2, -math.pi / 2 + tn, 20)[1:]
        xd, rd = r_dn * np.cos(ang_dn), (r_t + r_dn) + r_dn * np.sin(ang_dn)
        xn, rn = float(xd[-1]), float(rd[-1])
        xe = 0.80 * (r_e - r_t) / math.tan(math.radians(15.0))
        m1, m2 = math.tan(tn), math.tan(te)
        xq = (r_e - rn + m1 * xn - m2 * xe) / (m1 - m2)
        rq = rn + m1 * (xq - xn)
        tt = np.linspace(0.0, 1.0, 45)[1:]
        xb = (1 - tt) ** 2 * xn + 2 * (1 - tt) * tt * xq + tt**2 * xe
        rb = (1 - tt) ** 2 * rn + 2 * (1 - tt) * tt * rq + tt**2 * r_e
        x_m = np.concatenate([x_cyl, x_cone, xu, xd, xb])
        r_m = np.concatenate([r_cyl, r_cone, ru, rd, rb])
    spec = json.loads(COOLING_JSON.read_text(encoding="utf-8"))

    n_ch = int(spec["n_channels"])
    t_w = float(spec["wall_thickness_mm"]) / 1000.0
    h_ch = float(spec["channel_height_mm"]) / 1000.0
    t_rib = float(spec["rib_thickness_mm"]) / 1000.0

    # 1. Full 360° 48-channel wall
    tris_full = build_regen_wall_mesh(x_m, r_m, n_channels=n_ch, n_show=n_ch, t_w=t_w, h_ch=h_ch, t_rib=t_rib)
    full_path = OUT_DIR / "regen_cooling_wall_full_360.stl"
    _write_stl(tris_full, full_path, "regenCoolingWall48ChFull")
    print(f"Wrote FULL 360° STL    : {full_path} ({len(tris_full)} triangles)")

    # 2. Museum-grade 270° cutaway exposing 36 internal curving channels!
    n_cut = int(0.75 * n_ch)
    tris_cut = build_regen_wall_mesh(x_m, r_m, n_channels=n_ch, n_show=n_cut, t_w=t_w, h_ch=h_ch, t_rib=t_rib)
    cut_path = OUT_DIR / "regen_cooling_wall_cutaway_270.stl"
    _write_stl(tris_cut, cut_path, "regenCoolingWall48ChCutaway270")
    print(f"Wrote 270° CUTAWAY STL : {cut_path} ({len(tris_cut)} triangles)")

    # 3. Preview render (side-by-side cutaway 3D + zoomed throat end-view showing channels!)
    fig = plt.figure(figsize=(12.2, 5.2))
    fig.suptitle(
        f"48-Channel Regenerative Cooling Wall CAD (.STL) — t_w={t_w*1000:.1f} mm, h_ch={h_ch*1000:.1f} mm, t_rib={t_rib*1000:.1f} mm",
        fontsize=12.0,
        fontweight="bold",
        y=1.01,
    )

    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    verts = [[p * 1000.0 for p in tri] for tri in tris_cut]
    poly = Poly3DCollection(verts, facecolors="#c98049", edgecolors="none", alpha=1.0)
    ax1.add_collection3d(poly)
    ax1.set_xlim(-100, 72)
    ax1.set_ylim(-50, 50)
    ax1.set_zlim(-50, 50)
    ax1.view_init(elev=22, azim=-38)
    ax1.set_xlabel("Axial X [mm]")
    ax1.set_ylabel("Y [mm]")
    ax1.set_zlabel("Z [mm]")
    ax1.set_title("270° Cutaway View (CuCrZr / GRCop-42)")

    # Exact cross-section ring at throat (x = 0) showing all 48 rectangular cooling channels!
    ax2 = fig.add_subplot(1, 2, 2)
    i_t = int(np.argmin(r_m))
    rt = float(r_m[i_t]) * 1000.0
    r1t = rt + t_w * 1000.0
    r2t = r1t + h_ch * 1000.0
    r3t = r2t + 1.8
    th_all = np.linspace(0, 2 * math.pi, 360)
    ax2.fill(r3t * np.cos(th_all), r3t * np.sin(th_all), color="#c98049", label="Solid Copper Liner/Rib/Jacket")
    # Paint each of the 48 coolant channel slots light blue!
    dth_p = 2.0 * math.pi / n_ch
    dth_r = (t_rib * 1000.0) / (0.5 * (r1t + r2t))
    for j in range(n_ch):
        t_start = j * dth_p + dth_r
        t_end = (j + 1) * dth_p
        arc = np.linspace(t_start, t_end, 8)
        px = np.concatenate([r1t * np.cos(arc), r2t * np.cos(arc[::-1])])
        py = np.concatenate([r1t * np.sin(arc), r2t * np.sin(arc[::-1])])
        ax2.fill(px, py, color="#bfe6f7", edgecolor="#0b6e99", lw=0.45, label="LCH4 Coolant Channels (48×)" if j == 0 else None)
    ax2.fill(rt * np.cos(th_all), rt * np.sin(th_all), color="white")
    ax2.set_aspect("equal")
    ax2.set_xlabel("Y [mm]")
    ax2.set_ylabel("Z [mm]")
    ax2.set_title(f"Throat Cross-Section (x = 0, Dt = {2*rt:.2f} mm)")
    ax2.legend(loc="upper right", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "regen_cooling_wall_3d_preview.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved preview render   : {OUT_DIR / 'regen_cooling_wall_3d_preview.png'}")


if __name__ == "__main__":
    main()
