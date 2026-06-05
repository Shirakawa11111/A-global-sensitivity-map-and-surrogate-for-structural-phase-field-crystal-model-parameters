"""Perfect-crystal seeds and periodic grids for B-0 feasibility / B-II elastic runs.

One-mode triangular density seed (standard PFC initial condition):

    n(r) = psi_bar + A · Σ_{j=1,2,3} cos(G_j · r),

with the three first-shell reciprocal vectors |G_j| = k0 at 120°.  The crystal's
nearest-neighbour spacing is a = 4π/(√3 k0); the three-cosine sum is periodic on a
rectangular supercell  Lx0 × Ly0 = (4π/k0) × (4π/(√3 k0)).

The box spans an integer number of supercells in x (exactly commensurate) and a
near-square integer count in y; the grid uses a single isotropic spacing dx
(SCCHModel assumes dy = dx), so the y-extent is rounded to the nearest grid line
(≲0.5% residual — acceptable for feasibility classification; tightened for
elastic-grade runs in B-II).  All quantities DIMENSIONLESS.
"""
from __future__ import annotations

from typing import Tuple

import numpy as np


def triangular_grid(k0: float, n_cells_x: int = 6, pts_per_cell_x: int = 24
                    ) -> Tuple[int, int, float]:
    """Return ``(nx, ny, dx)`` for a near-square, x-commensurate triangular box."""
    Lx0 = 4.0 * np.pi / k0                       # x supercell period
    Ly0 = 4.0 * np.pi / (np.sqrt(3.0) * k0)      # y supercell period (= nn spacing a)
    dx = Lx0 / pts_per_cell_x
    nx = n_cells_x * pts_per_cell_x              # Lx = n_cells_x · Lx0  (exact)
    n_cells_y = max(1, int(round(n_cells_x * Lx0 / Ly0)))   # ≈ √3·n_cells_x → near-square
    ny = int(round(n_cells_y * Ly0 / dx))
    return nx, ny, dx


def triangular_seed(k0: float, psi_bar: float, amplitude: float = 0.3,
                    n_cells_x: int = 6, pts_per_cell_x: int = 24
                    ) -> Tuple[np.ndarray, float]:
    """Return ``(n_init, dx)`` — a one-mode triangular density on a periodic box."""
    nx, ny, dx = triangular_grid(k0, n_cells_x, pts_per_cell_x)
    x = np.arange(nx) * dx
    y = np.arange(ny) * dx
    X, Y = np.meshgrid(x, y)                     # shape (ny, nx)
    s3 = np.sqrt(3.0)
    G = [(k0, 0.0),
         (-0.5 * k0, 0.5 * s3 * k0),
         (-0.5 * k0, -0.5 * s3 * k0)]
    n = np.full((ny, nx), float(psi_bar), dtype=np.float64)
    for gx, gy in G:
        n += amplitude * np.cos(gx * X + gy * Y)
    return n, dx
