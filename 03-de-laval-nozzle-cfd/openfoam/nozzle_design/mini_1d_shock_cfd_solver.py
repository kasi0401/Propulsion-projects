"""Quasi-1D compressible finite-volume Euler CFD solver (Rusanov flux).

Actually marches conservation laws (mass, momentum, energy) in time with
shock-capturing numerical flux so users can run a real 3-level mesh
independence study and capture standing normal shocks directly in Python!
"""

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class Quasi1DResult:
    n_cells: int
    x_m: np.ndarray
    mach: np.ndarray
    pressure_pa: np.ndarray
    temperature_k: np.ndarray
    density_kg_m3: np.ndarray
    velocity_m_s: np.ndarray
    mass_flow_in: float
    mass_flow_out: float
    mass_error_pct: float
    iterations: int


def _rusanov_flux(u_l: np.ndarray, u_r: np.ndarray, gamma: float) -> np.ndarray:
    """Local Lax-Friedrichs (Rusanov) numerical flux for 1D Euler equations."""
    rho_l = np.maximum(u_l[0], 1e-9)
    vel_l = u_l[1] / rho_l
    p_l = np.maximum((gamma - 1.0) * (u_l[2] - 0.5 * rho_l * vel_l**2), 1e-3)
    a_l = np.sqrt(gamma * p_l / rho_l)

    rho_r = np.maximum(u_r[0], 1e-9)
    vel_r = u_r[1] / rho_r
    p_r = np.maximum((gamma - 1.0) * (u_r[2] - 0.5 * rho_r * vel_r**2), 1e-3)
    a_r = np.sqrt(gamma * p_r / rho_r)

    f_l = np.array([rho_l * vel_l, rho_l * vel_l**2 + p_l, vel_l * (u_l[2] + p_l)])
    f_r = np.array([rho_r * vel_r, rho_r * vel_r**2 + p_r, vel_r * (u_r[2] + p_r)])
    s_max = np.maximum(np.abs(vel_l) + a_l, np.abs(vel_r) + a_r)
    return 0.5 * (f_l + f_r) - 0.5 * s_max * (u_r - u_l)


def solve_quasi1d_euler(
    x_wall: np.ndarray,
    r_wall: np.ndarray,
    pc_pa: float,
    tc_k: float,
    p_ambient_pa: float,
    gamma: float,
    r_specific: float,
    n_cells: int = 120,
    cfl: float = 0.55,
    max_iter: int = 4500,
    supersonic_outlet: bool = True,
) -> Quasi1DResult:
    """Solve steady quasi-1D Euler nozzle flow on a uniform grid of ``n_cells``."""
    x_min = float(x_wall[0])
    x_max = float(x_wall[-1])
    edges = np.linspace(x_min, x_max, n_cells + 1)
    xc = 0.5 * (edges[:-1] + edges[1:])
    dx = edges[1] - edges[0]

    r_edge = np.interp(edges, x_wall, r_wall)
    a_edge = math.pi * r_edge**2
    a_cell = 0.5 * (a_edge[:-1] + a_edge[1:])
    da_edge = a_edge[1:] - a_edge[:-1]

    # Primitive initial condition: smooth linear ramp from stagnation to low P/high M
    g = gamma
    rho0 = pc_pa / (r_specific * tc_k)
    m_init = np.linspace(0.15, 2.2 if supersonic_outlet else 0.7, n_cells)
    p_init = pc_pa * (1.0 + 0.5 * (g - 1.0) * m_init**2) ** (-g / (g - 1.0))
    t_init = tc_k / (1.0 + 0.5 * (g - 1.0) * m_init**2)
    rho_init = p_init / (r_specific * t_init)
    v_init = m_init * np.sqrt(g * r_specific * t_init)

    # Conserved variables Q = A * [rho, rho*u, E]
    e_init = p_init / (g - 1.0) + 0.5 * rho_init * v_init**2
    q = np.vstack([a_cell * rho_init, a_cell * rho_init * v_init, a_cell * e_init])

    iters_done = 0
    for it in range(1, max_iter + 1):
        iters_done = it
        u = q / a_cell
        rho = np.maximum(u[0], 1e-9)
        vel = u[1] / rho
        p = np.maximum((g - 1.0) * (u[2] - 0.5 * rho * vel**2), 1e-3)
        a_snd = np.sqrt(g * p / rho)

        dt = cfl * dx / float(np.max(np.abs(vel) + a_snd))

        # Ghost cell: Subsonic stagnation inlet (fix P0, T0; extrapolate Mach/velocity)
        m_in = float(np.clip(vel[0] / a_snd[0], 0.01, 0.95))
        t_in = tc_k / (1.0 + 0.5 * (g - 1.0) * m_in**2)
        p_in = pc_pa * (1.0 + 0.5 * (g - 1.0) * m_in**2) ** (-g / (g - 1.0))
        rho_in = p_in / (r_specific * t_in)
        v_in = m_in * math.sqrt(g * r_specific * t_in)
        e_in = p_in / (g - 1.0) + 0.5 * rho_in * v_in**2
        u_ghost_l = np.array([rho_in, rho_in * v_in, e_in])

        # Ghost cell: Outlet (supersonic zero-gradient vs. subsonic fixed P_back)
        if supersonic_outlet and (vel[-1] / a_snd[-1]) >= 1.0:
            u_ghost_r = u[:, -1].copy()
        else:
            p_out = p_ambient_pa
            rho_out = rho[-1]
            v_out = vel[-1]
            e_out = p_out / (g - 1.0) + 0.5 * rho_out * v_out**2
            u_ghost_r = np.array([rho_out, rho_out * v_out, e_out])

        u_pad = np.column_stack([u_ghost_l, u, u_ghost_r])
        flux = _rusanov_flux(u_pad[:, :-1], u_pad[:, 1:], g) * a_edge

        # Area source term: [0, p * dA/dx, 0]
        src = np.zeros_like(q)
        src[1] = p * da_edge / dx

        dq = -(dt / dx) * (flux[:, 1:] - flux[:, :-1]) + dt * src
        q_new = q + dq

        if it % 200 == 0:
            rel_chg = float(np.max(np.abs(dq[0]) / np.maximum(q[0], 1e-12)))
            q = q_new
            if rel_chg < 1e-6:
                break
        else:
            q = q_new

    u = q / a_cell
    rho = np.maximum(u[0], 1e-9)
    vel = u[1] / rho
    p = np.maximum((g - 1.0) * (u[2] - 0.5 * rho * vel**2), 1e-3)
    t = p / (rho * r_specific)
    a_snd = np.sqrt(g * r_specific * t)
    mach = vel / a_snd

    mdot_arr = rho * vel * a_cell
    mdot_in = float(mdot_arr[0])
    mdot_out = float(mdot_arr[-1])
    mass_err = abs(mdot_in - mdot_out) / max(mdot_in, 1e-12) * 100.0

    return Quasi1DResult(
        n_cells=n_cells,
        x_m=xc,
        mach=mach,
        pressure_pa=p,
        temperature_k=t,
        density_kg_m3=rho,
        velocity_m_s=vel,
        mass_flow_in=mdot_in,
        mass_flow_out=mdot_out,
        mass_error_pct=mass_err,
        iterations=iters_done,
    )
