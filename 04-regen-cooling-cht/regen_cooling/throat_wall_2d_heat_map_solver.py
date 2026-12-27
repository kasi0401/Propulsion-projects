"""2D finite-volume steady conduction solver for one half-channel throat cross-section.

Captures the true 2D temperature gradient and rib 'fin effect' (why corners
between hot gas and coolant run hotter than 1D thermal resistance predicts!).
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from .metal_alloys_and_methane_coolant import Alloy


@dataclass(frozen=True)
class Throat2DResult:
    alloy: Alloy
    y_mm: np.ndarray  # Circumferential half-pitch [mm]
    z_mm: np.ndarray  # Radial depth from hot face [mm]
    temp_k: np.ndarray  # 2D temperature array (nz, ny), NaN inside coolant channel
    is_solid: np.ndarray
    t_max_hot_k: float
    t_min_wall_k: float
    t_center_rib_k: float
    heat_in_w_per_m: float
    heat_out_w_per_m: float
    energy_balance_err_pct: float


def solve_throat_rib_2d(
    alloy: Alloy,
    wall_t_m: float,
    channel_w_m: float,
    channel_h_m: float,
    rib_t_m: float,
    closeout_t_m: float,
    h_gas: float,
    t_aw_k: float,
    h_cool: float,
    t_cool_k: float,
    ny: int = 36,
    nz: int = 60,
) -> Throat2DResult:
    """Solve 2D steady Laplace conduction on a symmetric half-channel slice.

    Domain:
      y = 0        -> symmetry plane down center of coolant channel
      y = half_p   -> symmetry plane down center of metal rib
      z = 0        -> hot-gas inner wall (Robin BC: h_gas, T_aw)
      z = z_top    -> outer closeout jacket (adiabatic)
      channel cutout (0 <= y < w/2, wall_t <= z < wall_t + h) -> Robin BC (h_cool, T_cool)
    """
    half_p = 0.5 * (channel_w_m + rib_t_m)
    z_tot = wall_t_m + channel_h_m + closeout_t_m

    dy = half_p / ny
    dz = z_tot / nz
    yc = (np.arange(ny) + 0.5) * dy
    zc = (np.arange(nz) + 0.5) * dz

    is_solid = np.ones((nz, ny), dtype=bool)
    for j in range(nz):
        for i in range(ny):
            if yc[i] < 0.5 * channel_w_m and wall_t_m <= zc[j] < (wall_t_m + channel_h_m):
                is_solid[j, i] = False

    idx_map = -np.ones((nz, ny), dtype=int)
    n_unknown = 0
    for j in range(nz):
        for i in range(ny):
            if is_solid[j, i]:
                idx_map[j, i] = n_unknown
                n_unknown += 1

    k = alloy.k_w_m_k
    # Conductances per unit axial length [W/(m*K)]
    gy = k * dz / dy
    gz = k * dy / dz

    # Robin series resistance to boundary face (half-cell conduction + convection)
    g_hot = 1.0 / (1.0 / (h_gas * dy) + 0.5 * dz / (k * dy))
    g_cool_hor = 1.0 / (1.0 / (h_cool * dy) + 0.5 * dz / (k * dy))
    g_cool_ver = 1.0 / (1.0 / (h_cool * dz) + 0.5 * dy / (k * dz))

    mat = lil_matrix((n_unknown, n_unknown), dtype=float)
    rhs = np.zeros(n_unknown, dtype=float)

    for j in range(nz):
        for i in range(ny):
            row = idx_map[j, i]
            if row < 0:
                continue
            diag = 0.0

            # Left (i - 1)
            if i > 0:
                if is_solid[j, i - 1]:
                    diag += gy
                    mat[row, idx_map[j, i - 1]] -= gy
                else:
                    # Channel side wall (cooled!)
                    diag += g_cool_ver
                    rhs[row] += g_cool_ver * t_cool_k

            # Right (i + 1)
            if i < ny - 1:
                if is_solid[j, i + 1]:
                    diag += gy
                    mat[row, idx_map[j, i + 1]] -= gy
                else:
                    diag += g_cool_ver
                    rhs[row] += g_cool_ver * t_cool_k

            # Bottom (j - 1) -> hot gas face if j == 0
            if j == 0:
                diag += g_hot
                rhs[row] += g_hot * t_aw_k
            else:
                if is_solid[j - 1, i]:
                    diag += gz
                    mat[row, idx_map[j - 1, i]] -= gz
                else:
                    # Top of coolant channel (cooled!)
                    diag += g_cool_hor
                    rhs[row] += g_cool_hor * t_cool_k

            # Top (j + 1) -> outer jacket adiabatic if j == nz - 1
            if j < nz - 1:
                if is_solid[j + 1, i]:
                    diag += gz
                    mat[row, idx_map[j + 1, i]] -= gz
                else:
                    # Bottom floor of coolant channel (cooled!)
                    diag += g_cool_hor
                    rhs[row] += g_cool_hor * t_cool_k

            mat[row, row] = diag

    sol = spsolve(mat.tocsr(), rhs)
    temp = np.full((nz, ny), np.nan, dtype=float)
    for j in range(nz):
        for i in range(ny):
            if idx_map[j, i] >= 0:
                temp[j, i] = sol[idx_map[j, i]]

    # Energy balance check: total heat entering hot face vs leaving to coolant
    q_in = float(np.sum(g_hot * (t_aw_k - temp[0, :])))
    q_out = 0.0
    for j in range(nz):
        for i in range(ny):
            if not is_solid[j, i]:
                continue
            if i > 0 and not is_solid[j, i - 1]:
                q_out += g_cool_ver * (temp[j, i] - t_cool_k)
            if i < ny - 1 and not is_solid[j, i + 1]:
                q_out += g_cool_ver * (temp[j, i] - t_cool_k)
            if j > 0 and not is_solid[j - 1, i]:
                q_out += g_cool_hor * (temp[j, i] - t_cool_k)
            if j < nz - 1 and not is_solid[j + 1, i]:
                q_out += g_cool_hor * (temp[j, i] - t_cool_k)

    eb_err = abs(q_in - q_out) / max(q_in, 1.0) * 100.0
    valid = temp[is_solid]
    return Throat2DResult(
        alloy=alloy,
        y_mm=yc * 1000.0,
        z_mm=zc * 1000.0,
        temp_k=temp,
        is_solid=is_solid,
        t_max_hot_k=float(np.max(valid)),
        t_min_wall_k=float(np.min(valid)),
        t_center_rib_k=float(temp[0, -1]),
        heat_in_w_per_m=q_in,
        heat_out_w_per_m=q_out,
        energy_balance_err_pct=float(eb_err),
    )
