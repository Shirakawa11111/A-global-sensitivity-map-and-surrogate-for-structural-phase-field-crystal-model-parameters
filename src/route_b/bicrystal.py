"""Synthetic symmetric-tilt bicrystal density fields for grain-boundary energy (B-III).

Two triangular grains whose one-mode reciprocal vectors are rotated by ±θ_tilt/2,
arranged in a periodic box with the grain boundary plane along y (GB normal x).  A
tanh "top-hat" domain function places grain(+) in [Lx/4, 3Lx/4] and grain(−) in the
wrap-around remainder → TWO GBs per periodic cell (at x = Lx/4 and 3Lx/4).

The field is relaxed (λ=0, pure XPFC) by route_b.gb; the GB excess energy is
F_bicrystal − f0·Area over 2·L_GB.  For non-coincidence angles the construction
carries a small residual bulk strain — acceptable for the *sensitivity* of γ to the
XPFC parameters (≈constant across θ_xpfc samples); CSL angles / larger boxes are a
refinement (B-III-d).  All DIMENSIONLESS.
"""
from __future__ import annotations

from typing import Tuple

import numpy as np


def bicrystal_seed(a: float, psi_bar: float, theta_tilt_deg: float, *,
                   n_cells_x: int = 14, pts_per_cell: int = 16,
                   amplitude: float = 0.3, wall_frac: float = 0.04
                   ) -> Tuple[np.ndarray, float, Tuple[int, int], float]:
    """Return (n_init, dx, (ny, nx), L_GB) for a symmetric-tilt bicrystal at lattice a."""
    k0 = 4.0 * np.pi / (np.sqrt(3.0) * a)        # crystal first-shell |G| at lattice a
    Lx0 = 4.0 * np.pi / k0                        # x supercell of an axis-aligned grain (=√3 a)
    dx = Lx0 / pts_per_cell
    nx = n_cells_x * pts_per_cell
    Lx = nx * dx
    ny = nx                                       # near-square box
    Ly = ny * dx
    x = np.arange(nx) * dx
    y = np.arange(ny) * dx
    X, Y = np.meshgrid(x, y)                       # (ny, nx)

    half = np.radians(theta_tilt_deg) / 2.0
    base = (0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0)

    def grain(sign: int) -> np.ndarray:
        g = np.zeros((ny, nx))
        for a0 in base:
            gx = k0 * np.cos(a0 + sign * half)
            gy = k0 * np.sin(a0 + sign * half)
            g += np.cos(gx * X + gy * Y)
        return g

    wall = wall_frac * Lx
    # top-hat: 1 in [Lx/4, 3Lx/4] (grain +), 0 in the wrap-around (grain −) → 2 GBs
    w = 0.5 * (np.tanh((X - 0.25 * Lx) / wall) - np.tanh((X - 0.75 * Lx) / wall))
    n = psi_bar + amplitude * (w * grain(+1) + (1.0 - w) * grain(-1))
    return n, dx, (ny, nx), Ly
