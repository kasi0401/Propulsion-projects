"""Compute Stage-1 HPC velocity triangles & free-vortex twist straight from Project 1."""

from dataclasses import dataclass
import math
from typing import Dict, List

import numpy as np


@dataclass(frozen=True)
class SpanStation:
    label: str
    radius_m: float
    blade_speed_u_m_s: float
    v_theta2_m_s: float
    beta1_deg: float  # Relative inlet flow angle (from axial)
    beta2_deg: float  # Relative exit flow angle (from axial)
    stagger_deg: float  # Chord angle relative to axial
    camber_deg: float  # Total turning angle (beta1 - beta2)
    chord_m: float
    thickness_ratio: float
    w1_m_s: float  # Relative inlet speed
    w2_m_s: float  # Relative exit speed
    rel_mach_inlet: float
    pressure_rise_pa: float  # Static stage pressure rise estimate


@dataclass(frozen=True)
class RotorDesign:
    rpm: float
    omega_rad_s: float
    n_blades: int
    n_igv_upstream: int  # Assumed upstream guide vane count for Campbell diagram
    r_hub_m: float
    r_tip_m: float
    t0_in_k: float
    p0_in_pa: float
    stage_pr: float
    eta_stage: float
    axial_velocity_m_s: float
    work_per_kg_j: float
    rho_inlet_kg_m3: float
    midspan_solidity: float
    stations: List[SpanStation]


def design_hpc_stage1_rotor(
    p1_spec: Dict,
    n_hpc_stages: int = 10,
    rpm: float = 12000.0,
    r_hub_m: float = 0.18,
    r_tip_m: float = 0.28,
    n_blades: int = 36,
    n_igv_upstream: int = 28,
    axial_velocity_m_s: float = 165.0,
    eta_stage: float = 0.88,
    gamma: float = 1.40,
    cp: float = 1004.5,
) -> RotorDesign:
    """Design a free-vortex Stage-1 HPC rotor matching Project 1 Station 13 inlet."""
    st13 = p1_spec["stations_t0_k_p0_pa"]["13"]
    t01 = float(st13["T0_K"])
    p01 = float(st13["P0_Pa"])
    hpc_pr_total = float(p1_spec["cycle_design"]["hpc_pressure_ratio"])
    stage_pr = hpc_pr_total ** (1.0 / n_hpc_stages)

    # Euler specific work required for target stage pressure ratio
    exp_g = (gamma - 1.0) / gamma
    dt0_stage = t01 * (stage_pr**exp_g - 1.0) / eta_stage
    work_per_kg = cp * dt0_stage

    r_air = cp * exp_g
    t1_static = t01 - (axial_velocity_m_s**2) / (2.0 * cp)
    p1_static = p01 * (t1_static / t01) ** (1.0 / exp_g)
    rho1 = p1_static / (r_air * t1_static)
    a1 = math.sqrt(gamma * r_air * t1_static)

    # Pressure rise across single stage (used for aero bending load baseline)
    p02 = p01 * stage_pr
    dp_stage = p02 - p01

    omega = rpm * 2.0 * math.pi / 60.0
    n_stations = 9
    radii = np.linspace(r_hub_m, r_tip_m, n_stations)
    chords = np.linspace(0.052, 0.044, n_stations)      # Slight chord taper toward tip
    t_ratios = np.linspace(0.10, 0.05, n_stations)      # Thicker root, sleeker tip!

    stations: List[SpanStation] = []
    for idx, (r, ch, tr) in enumerate(zip(radii, chords, t_ratios)):
        frac = idx / (n_stations - 1)
        label = "Hub" if idx == 0 else ("Tip" if idx == n_stations - 1 else ("Mid" if idx == n_stations // 2 else f"{int(frac*100)}%"))
        u = omega * float(r)
        # Free-vortex work match with zero inlet swirl (V_theta1 = 0): U * V_theta2 = work
        v_th2 = work_per_kg / u
        beta1 = math.atan2(u, axial_velocity_m_s)
        beta2 = math.atan2(u - v_th2, axial_velocity_m_s)
        turning = beta1 - beta2
        stagger = 0.5 * (beta1 + beta2)
        w1 = math.hypot(axial_velocity_m_s, u)
        w2 = math.hypot(axial_velocity_m_s, u - v_th2)
        m1_rel = w1 / a1

        stations.append(
            SpanStation(
                label=label,
                radius_m=float(r),
                blade_speed_u_m_s=u,
                v_theta2_m_s=v_th2,
                beta1_deg=math.degrees(beta1),
                beta2_deg=math.degrees(beta2),
                stagger_deg=math.degrees(stagger),
                camber_deg=math.degrees(turning),
                chord_m=float(ch),
                thickness_ratio=float(tr),
                w1_m_s=w1,
                w2_m_s=w2,
                rel_mach_inlet=m1_rel,
                pressure_rise_pa=dp_stage,
            )
        )

    r_mid = 0.5 * (r_hub_m + r_tip_m)
    pitch_mid = 2.0 * math.pi * r_mid / n_blades
    solidity_mid = stations[n_stations // 2].chord_m / pitch_mid

    return RotorDesign(
        rpm=rpm,
        omega_rad_s=omega,
        n_blades=n_blades,
        n_igv_upstream=n_igv_upstream,
        r_hub_m=r_hub_m,
        r_tip_m=r_tip_m,
        t0_in_k=t01,
        p0_in_pa=p01,
        stage_pr=stage_pr,
        eta_stage=eta_stage,
        axial_velocity_m_s=axial_velocity_m_s,
        work_per_kg_j=work_per_kg,
        rho_inlet_kg_m3=rho1,
        midspan_solidity=solidity_mid,
        stations=stations,
    )
