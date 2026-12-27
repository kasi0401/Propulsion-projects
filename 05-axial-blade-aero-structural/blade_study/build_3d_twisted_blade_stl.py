"""Generate a smooth watertight 3D twisted axial compressor blade CAD (.STL)."""

import math
from pathlib import Path
from typing import List, Tuple

import numpy as np

from .velocity_triangles_and_blade_angles import RotorDesign, SpanStation


def sample_cambered_airfoil(
    chord: float,
    thickness_ratio: float,
    camber_deg: float,
    stagger_deg: float,
    n_half: int = 24,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build a closed 2D cambered compressor airfoil loop (axial X, tangential Y).

    Uses a circular-arc camber line (typical NACA-65 style) + standard NACA
    thickness distribution, rotated by stagger angle around mid-chord.
    Returns closed ring of (2*n_half - 2) points ordered counter-clockwise.
    """
    # Cosine clustering packs extra points near leading & trailing edges
    beta = np.linspace(0.0, math.pi, n_half)
    s = 0.5 * (1.0 - np.cos(beta))  # 0 (LE) -> 1 (TE)

    # Max camber from circular-arc turning angle
    theta = math.radians(max(4.0, camber_deg))
    m_camber = 0.5 * math.tan(theta / 4.0)  # height / chord
    yc = 4.0 * m_camber * s * (1.0 - s)
    dyc = 4.0 * m_camber * (1.0 - 2.0 * s)
    ang = np.arctan(dyc)

    # NACA 4-digit thickness distribution (closed TE)
    t_max = thickness_ratio
    yt = (
        5.0
        * t_max
        * (
            0.2969 * np.sqrt(np.maximum(s, 1e-10))
            - 0.1260 * s
            - 0.3516 * s**2
            + 0.2843 * s**3
            - 0.1036 * s**4
        )
    )

    # Upper & lower surfaces in chord frame (centered at mid-chord)
    xu = (s - yt * np.sin(ang) - 0.5) * chord
    yu = (yc + yt * np.cos(ang)) * chord
    xl = (s + yt * np.sin(ang) - 0.5) * chord
    yl = (yc - yt * np.cos(ang)) * chord

    # Single closed loop (TE -> upper -> LE -> lower -> TE, no duplicate LE/TE)
    x_loc = np.concatenate([xu[::-1], xl[1:-1]])
    y_loc = np.concatenate([yu[::-1], yl[1:-1]])

    # Rotate by stagger angle around mid-chord stacking axis
    st = math.radians(stagger_deg)
    x_rot = x_loc * math.cos(st) - y_loc * math.sin(st)
    y_rot = x_loc * math.sin(st) + y_loc * math.cos(st)
    return x_rot, y_rot


def _tri_normal(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    n = np.cross(p2 - p1, p3 - p1)
    norm = float(np.linalg.norm(n))
    return n / norm if norm > 1e-18 else np.array([0.0, 0.0, 1.0])


def build_twisted_blade_stl(
    rotor: RotorDesign, out_stl: Path, n_half: int = 24
) -> Tuple[List[Tuple[np.ndarray, np.ndarray, np.ndarray]], List[np.ndarray]]:
    """Loft all radial stations along Z = radius into a watertight 3D blade .STL."""
    rings: List[np.ndarray] = []
    for st in rotor.stations:
        xs, ys = sample_cambered_airfoil(
            st.chord_m, st.thickness_ratio, st.camber_deg, st.stagger_deg, n_half=n_half
        )
        zs = np.full_like(xs, st.radius_m)
        rings.append(np.column_stack([xs, ys, zs]))

    tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    n_pts = len(rings[0])

    # Side loft triangles between consecutive radial stations
    for k in range(len(rings) - 1):
        r0, r1 = rings[k], rings[k + 1]
        for i in range(n_pts):
            inext = (i + 1) % n_pts
            tris.append((r0[i], r0[inext], r1[inext]))
            tris.append((r0[i], r1[inext], r1[i]))

    # Cap root (normal -Z) and tip (normal +Z) so STL is 100% watertight
    c_root = np.mean(rings[0], axis=0)
    c_tip = np.mean(rings[-1], axis=0)
    for i in range(n_pts):
        inext = (i + 1) % n_pts
        tris.append((c_root, rings[0][inext], rings[0][i]))
        tris.append((c_tip, rings[-1][i], rings[-1][inext]))

    lines = ["solid axialCompressorBlade"]
    for p1, p2, p3 in tris:
        n = _tri_normal(p1, p2, p3)
        lines.append(f"  facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}")
        lines.append("    outer loop")
        for p in (p1, p2, p3):
            lines.append(f"      vertex {p[0]:.7f} {p[1]:.7f} {p[2]:.7f}")
        lines.append("    endloop")
        lines.append("  endfacet")
    lines.append("endsolid axialCompressorBlade")
    out_stl.parent.mkdir(parents=True, exist_ok=True)
    out_stl.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return tris, rings
