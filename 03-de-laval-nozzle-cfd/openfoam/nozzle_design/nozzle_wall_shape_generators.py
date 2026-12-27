"""De Laval nozzle contour generators: 15-deg conical, 80% Rao bell, and 2D MoC."""

from dataclasses import dataclass
import math
from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd

from .supersonic_flow_and_shock_math import mach_from_prandtl_meyer, prandtl_meyer


@dataclass(frozen=True)
class NozzleContour:
    name: str
    x_m: np.ndarray  # Axial coordinate (x = 0 at throat!)
    r_m: np.ndarray  # Wall radius
    length_diverging_m: float
    throat_radius_m: float
    exit_radius_m: float
    theta_n_deg: float
    theta_e_deg: float


@dataclass(frozen=True)
class MoCResult:
    wall_x: np.ndarray
    wall_y: np.ndarray
    char_segments: List[Tuple[Tuple[float, float], Tuple[float, float]]]
    exit_mach: float
    theta_max_deg: float


def rao_bell_angles_80pct(expansion_ratio: float) -> Tuple[float, float]:
    """Interpolate (theta_n, theta_e) [deg] for an 80% Rao parabolic bell nozzle.

    Source: Huzel & Huang, 'Modern Engineering for Design of Liquid-Propellant
    Rocket Engines', standard 80% bell parabolic approximation curves.
    """
    eps_table = np.array([4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0])
    tn_table = np.array([21.5, 23.0, 24.5, 26.5, 28.0, 30.2, 31.8, 34.0, 36.5])
    te_table = np.array([14.5, 13.8, 13.2, 12.2, 11.4, 10.2, 9.5, 8.5, 7.2])
    eps = float(np.clip(expansion_ratio, eps_table[0], eps_table[-1]))
    return float(np.interp(eps, eps_table, tn_table)), float(
        np.interp(eps, eps_table, te_table)
    )


def _chamber_and_converging(
    r_t: float,
    r_c: float,
    l_chamber: float,
    conv_half_angle_deg: float,
    n_conv: int = 40,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build chamber cylinder + converging cone + 1.5*Rt upstream throat arc."""
    theta_c = math.radians(conv_half_angle_deg)
    r_up = 1.5 * r_t

    # Upstream throat circular arc from -theta_c to 0 (throat at x=0, r=Rt)
    ang_up = np.linspace(-math.pi / 2.0 - theta_c, -math.pi / 2.0, n_conv)
    x_arc = r_up * np.cos(ang_up)
    r_arc = (r_t + r_up) + r_up * np.sin(ang_up)

    x_tan = float(x_arc[0])
    r_tan = float(r_arc[0])

    # Straight converging ramp from chamber wall r_c down to tangent point (x_tan, r_tan)
    dx_cone = (r_c - r_tan) / math.tan(theta_c)
    x_cone_start = x_tan - dx_cone
    x_cone = np.linspace(x_cone_start, x_tan, 20, endpoint=False)
    r_cone = r_c - (x_cone - x_cone_start) * math.tan(theta_c)

    # Cylindrical combustion chamber (include shortened section for CFD inlet readability)
    x_cyl = np.linspace(x_cone_start - l_chamber, x_cone_start, 25, endpoint=False)
    r_cyl = np.full_like(x_cyl, r_c)

    x = np.concatenate([x_cyl, x_cone, x_arc])
    r = np.concatenate([r_cyl, r_cone, r_arc])
    return x, r


def build_conical_nozzle(
    r_t: float,
    r_e: float,
    r_c: float,
    l_chamber: float = 0.08,
    conv_half_angle_deg: float = 35.0,
    div_half_angle_deg: float = 15.0,
) -> NozzleContour:
    """Build standard 15-deg conical diverging nozzle with 0.382*Rt downstream arc."""
    x_in, r_in = _chamber_and_converging(r_t, r_c, l_chamber, conv_half_angle_deg)

    alpha = math.radians(div_half_angle_deg)
    r_dn = 0.382 * r_t
    ang_dn = np.linspace(-math.pi / 2.0, -math.pi / 2.0 + alpha, 25)[1:]
    x_arc = r_dn * np.cos(ang_dn)
    r_arc = (r_t + r_dn) + r_dn * np.sin(ang_dn)

    x_n, r_n = float(x_arc[-1]), float(r_arc[-1])
    dx_cone = (r_e - r_n) / math.tan(alpha)
    x_cone = np.linspace(x_n, x_n + dx_cone, 60)[1:]
    r_cone = r_n + (x_cone - x_n) * math.tan(alpha)

    x = np.concatenate([x_in, x_arc, x_cone])
    r = np.concatenate([r_in, r_arc, r_cone])
    return NozzleContour(
        name=f"Conical {div_half_angle_deg:.0f}°",
        x_m=x,
        r_m=r,
        length_diverging_m=float(x[-1]),
        throat_radius_m=r_t,
        exit_radius_m=r_e,
        theta_n_deg=div_half_angle_deg,
        theta_e_deg=div_half_angle_deg,
    )


def build_rao_bell_nozzle(
    r_t: float,
    r_e: float,
    r_c: float,
    l_chamber: float = 0.08,
    conv_half_angle_deg: float = 35.0,
    bell_pct: float = 0.80,
) -> NozzleContour:
    """Build 80% Rao parabolic bell nozzle with C1 tangent continuity at N and E."""
    eps = (r_e / r_t) ** 2
    theta_n_deg, theta_e_deg = rao_bell_angles_80pct(eps)
    theta_n = math.radians(theta_n_deg)
    theta_e = math.radians(theta_e_deg)

    x_in, r_in = _chamber_and_converging(r_t, r_c, l_chamber, conv_half_angle_deg)

    # Downstream throat circular arc (radius 0.382 * Rt) from 0 to theta_n
    r_dn = 0.382 * r_t
    ang_dn = np.linspace(-math.pi / 2.0, -math.pi / 2.0 + theta_n, 30)[1:]
    x_arc = r_dn * np.cos(ang_dn)
    r_arc = (r_t + r_dn) + r_dn * np.sin(ang_dn)

    # Inflection point N and bell length = bell_pct * L_conical_15deg
    x_n, r_n = float(x_arc[-1]), float(r_arc[-1])
    x_e = bell_pct * (r_e - r_t) / math.tan(math.radians(15.0))
    r_e_pt = r_e

    # Quadratic Bezier control point Q = intersection of tangent lines at N and E
    m1 = math.tan(theta_n)
    m2 = math.tan(theta_e)
    x_q = (r_e_pt - r_n + m1 * x_n - m2 * x_e) / (m1 - m2)
    r_q = r_n + m1 * (x_q - x_n)

    t = np.linspace(0.0, 1.0, 90)[1:]
    x_bell = (1.0 - t) ** 2 * x_n + 2.0 * (1.0 - t) * t * x_q + t**2 * x_e
    r_bell = (1.0 - t) ** 2 * r_n + 2.0 * (1.0 - t) * t * r_q + t**2 * r_e_pt

    x = np.concatenate([x_in, x_arc, x_bell])
    r = np.concatenate([r_in, r_arc, r_bell])
    return NozzleContour(
        name=f"Rao {int(bell_pct*100)}% Bell",
        x_m=x,
        r_m=r,
        length_diverging_m=float(x_e),
        throat_radius_m=r_t,
        exit_radius_m=r_e,
        theta_n_deg=theta_n_deg,
        theta_e_deg=theta_e_deg,
    )


def build_moc_minimum_length(
    y_throat: float, exit_mach: float, gamma: float, n_char: int = 12
) -> MoCResult:
    """2D planar Method of Characteristics (MoC) minimum-length shock-free nozzle.

    Uses compatibility relations K- = theta + nu and K+ = theta - nu on a
    characteristic grid originating at the sharp sonic throat corner (0, y_t).
    """
    nu_exit = prandtl_meyer(exit_mach, gamma)
    theta_max = 0.5 * nu_exit  # Radians

    # Initial fan angles theta_0..theta_max at corner (0, y_t)
    theta_0 = math.radians(0.5)
    thetas_init = np.linspace(theta_0, theta_max, n_char)

    # Storage for interior mesh points (indexed by i = fan ray, j = downstream step)
    # Row i starts on the centerline (j=0) where theta = 0, K- = 2*theta_init[i]
    pts: dict[Tuple[int, int], Tuple[float, float, float, float, float]] = {}
    # Each tuple: (x, y, theta, nu, mach)
    char_segments: List[Tuple[Tuple[float, float], Tuple[float, float]]] = []

    def _mu(m: float) -> float:
        return math.asin(min(1.0, 1.0 / max(1.0, m)))

    def _intersect(
        p1: Tuple[float, float], slope1: float, p2: Tuple[float, float], slope2: float
    ) -> Tuple[float, float]:
        x1, y1 = p1
        x2, y2 = p2
        x = (y2 - y1 + slope1 * x1 - slope2 * x2) / (slope1 - slope2)
        y = y1 + slope1 * (x - x1)
        return x, y

    corner = (0.0, y_throat)

    # Solve triangular characteristic web (i = C- line index 0..n_char-1, j = C+ reflection 0..n_char-1-i)
    for i in range(n_char):
        # First point on row i lies on centerline (y = 0, theta = 0)
        k_minus = 2.0 * float(thetas_init[i])  # Since at corner theta = nu = thetas_init[i]
        theta_c = 0.0
        nu_c = k_minus
        m_c = mach_from_prandtl_meyer(nu_c, gamma)
        if i == 0:
            slope_cm = math.tan(0.5 * (float(thetas_init[0]) - _mu(mach_from_prandtl_meyer(float(thetas_init[0]), gamma)) + theta_c - _mu(m_c)))
            x_c = -y_throat / slope_cm
            pts[(0, 0)] = (x_c, 0.0, theta_c, nu_c, m_c)
            char_segments.append((corner, (x_c, 0.0)))
        else:
            xp, yp, tp, _, mp = pts[(i - 1, 1)]
            # Intersection of C- from previous row's j=1 point with centerline y=0
            slope_cm = math.tan(0.5 * (tp - _mu(mp) + theta_c - _mu(m_c)))
            x_c = xp - yp / slope_cm
            pts[(i, 0)] = (x_c, 0.0, theta_c, nu_c, m_c)
            char_segments.append(((xp, yp), (x_c, 0.0)))

        # March along C+ reflection (j = 1 .. n_char - 1 - i)
        for j in range(1, n_char - i):
            km = 2.0 * float(thetas_init[i + j])
            kp = -2.0 * float(thetas_init[i])
            theta_ij = 0.5 * (km + kp)
            nu_ij = 0.5 * (km - kp)
            m_ij = mach_from_prandtl_meyer(nu_ij, gamma)

            x_prev, y_prev, t_prev, _, m_prev = pts[(i, j - 1)]
            slope_cp = math.tan(0.5 * (t_prev + _mu(m_prev) + theta_ij + _mu(m_ij)))

            if i == 0:
                t_orig = float(thetas_init[j])
                m_orig = mach_from_prandtl_meyer(t_orig, gamma)
                slope_cm = math.tan(0.5 * (t_orig - _mu(m_orig) + theta_ij - _mu(m_ij)))
                x_ij, y_ij = _intersect((x_prev, y_prev), slope_cp, corner, slope_cm)
                char_segments.append((corner, (x_ij, y_ij)))
            else:
                x_up, y_up, t_up, _, m_up = pts[(i - 1, j + 1)]
                slope_cm = math.tan(0.5 * (t_up - _mu(m_up) + theta_ij - _mu(m_ij)))
                x_ij, y_ij = _intersect((x_prev, y_prev), slope_cp, (x_up, y_up), slope_cm)
                char_segments.append(((x_up, y_up), (x_ij, y_ij)))

            pts[(i, j)] = (x_ij, y_ij, theta_ij, nu_ij, m_ij)
            char_segments.append(((x_prev, y_prev), (x_ij, y_ij)))

    # Trace upper wall by matching local streamline slope to each terminal C+ ray
    wall_x = [0.0]
    wall_y = [y_throat]
    theta_wall_prev = theta_max
    for i in range(n_char):
        j_end = n_char - 1 - i
        x_p, y_p, t_p, _, m_p = pts[(i, j_end)]
        slope_w = math.tan(0.5 * (theta_wall_prev + t_p))
        slope_cp = math.tan(t_p + _mu(m_p))
        xw, yw = _intersect((wall_x[-1], wall_y[-1]), slope_w, (x_p, y_p), slope_cp)
        wall_x.append(xw)
        wall_y.append(yw)
        char_segments.append(((x_p, y_p), (xw, yw)))
        theta_wall_prev = t_p

    return MoCResult(
        wall_x=np.array(wall_x, dtype=float),
        wall_y=np.array(wall_y, dtype=float),
        char_segments=char_segments,
        exit_mach=exit_mach,
        theta_max_deg=math.degrees(theta_max),
    )


def export_cad_csv(contour: NozzleContour, out_path: Path) -> None:
    """Save nozzle wall points in mm (2D) and meters (3D X-Y-0 for CAD spline import)."""
    df = pd.DataFrame(
        {
            "x_mm": np.round(contour.x_m * 1000.0, 4),
            "r_mm": np.round(contour.r_m * 1000.0, 4),
            "x_m": contour.x_m,
            "y_m": contour.r_m,
            "z_m": np.zeros_like(contour.x_m),
        }
    )
    df.to_csv(out_path, index=False)
