"""CSL-commensurate symmetric-tilt bicrystal for grain-boundary energy (B-III, retrofit).

Non-CSL bicrystals collapse under relaxation (one grain is eliminated → single
crystal + liquid pocket).  At a coincidence-site-lattice (CSL) misorientation the
two grains are DEGENERATE, exactly-periodic crystals, so a symmetric-tilt GB is a
stable periodic defect.

2D triangular lattice (primitive A1=(1,0), A2=(1/2,√3/2), constant a).  Symmetric
tilt from integers (m,n):
    v1 = m·A1 + n·A2,  v2 = n·A1 + m·A2   (|v1|=|v2|=√Σ·a,  Σ=m²+mn+n²)
    θ  = angle(v1, v2)                     (the misorientation, mod 60°)
Each grain is rotated so its v1 (resp. v2) lies along the GB (ŷ); both then share a
y-period of √Σ·a, so a box Ly = k·√Σ·a is periodic for BOTH grains.  The density is
a sum of Gaussian peaks at the rotated lattice sites, with x/y periodic images so
the field is exactly periodic (two symmetric-tilt GBs, at x=0/Lx and x=Lx/2).
All DIMENSIONLESS.
"""
from __future__ import annotations

from math import gcd
from typing import Tuple

import numpy as np

A1 = np.array([1.0, 0.0])
A2 = np.array([0.5, np.sqrt(3.0) / 2.0])


def csl_symmetric_tilt(m: int, n: int):
    """Return (Sigma, theta_rad, v1, v2) for the (m,n) symmetric-tilt CSL."""
    v1 = m * A1 + n * A2
    v2 = n * A1 + m * A2
    Sigma = m * m + m * n + n * n
    theta = float(np.arccos(np.clip(np.dot(v1, v2) / np.dot(v1, v1), -1.0, 1.0)))
    return Sigma, theta, v1, v2


def _rot(phi: float) -> np.ndarray:
    c, s = np.cos(phi), np.sin(phi)
    return np.array([[c, -s], [s, c]])


def csl_bicrystal(m: int, n: int, a: float, psi_bar: float, *, bicrystal: bool = True,
                  n_g: int = 4, n_h: int = 4, pts_per_a: int = 10,
                  amplitude: float = 1.0, sigma_frac: float = 0.28
                  ) -> Tuple[np.ndarray, float, Tuple[int, int], float, int, float]:
    """Build a CSL bicrystal (or single grain if ``bicrystal=False``) density field.

    Returns (n_init, dx, (ny, nx), L_GB, Sigma, theta_deg).
    """
    Sigma, theta, v1, v2 = csl_symmetric_tilt(m, n)
    yper = np.sqrt(Sigma) * a                      # GB-parallel period (= |v1| of both grains)
    # grain x-period = shortest lattice vector ⊥ v1 (so the box is x-commensurate too →
    # the single-grain reference is unfrustrated; otherwise γ comes out spuriously <0)
    p, q = 2 * n + m, -(2 * m + n)
    d = gcd(abs(p), abs(q)) or 1
    p, q = p // d, q // d
    xper = np.sqrt(p * p + p * q + q * q) * a
    Ly = n_g * yper
    Lx = 2 * n_h * xper                             # 2 grains → 2 GBs; commensurate in x
    dx = a / pts_per_a
    nx = int(round(Lx / dx)); Lx = nx * dx
    ny = int(round(Ly / dx)); Ly = ny * dx
    xs = np.arange(nx) * dx
    ys = np.arange(ny) * dx
    X, Y = np.meshgrid(xs, ys)                       # (ny, nx)
    sigma = sigma_frac * a

    # rotation putting v1 (grain A) / v2 (grain B) along +y (the GB direction)
    rotA = np.pi / 2.0 - np.arctan2(v1[1], v1[0])
    rotB = np.pi / 2.0 - np.arctan2(v2[1], v2[0])

    def grain_field(rot: float, xlo: float, xhi: float) -> np.ndarray:
        Rg = _rot(rot)
        ncov = int(2 * max(Lx, Ly) / a) + 4
        ij = np.array([[i, j] for i in range(-ncov, ncov) for j in range(-ncov, ncov)])
        latt = (ij[:, 0:1] * A1 + ij[:, 1:2] * A2) * a      # (Npts,2)
        pts = latt @ Rg.T
        pad = 4 * sigma
        keep = (pts[:, 0] > xlo - pad) & (pts[:, 0] < xhi + pad)
        pts = pts[keep]
        field = np.zeros((ny, nx))
        for px, py in pts:                                   # x AND y periodic images
            for ix in (px - Lx, px, px + Lx):
                if ix < xlo - pad or ix > xhi + pad:
                    continue
                for iy in (py - Ly, py, py + Ly):
                    field += np.exp(-(((X - ix) ** 2 + (Y - iy) ** 2) / (2 * sigma ** 2)))
        return field

    if bicrystal:
        f = grain_field(rotA, -1e-9, Lx / 2) + grain_field(rotB, Lx / 2, Lx + 1e-9)
    else:
        f = grain_field(rotA, -1e-9, Lx + 1e-9)              # single grain A reference
    n_init = psi_bar + amplitude * f
    return n_init, dx, (ny, nx), Ly, Sigma, float(np.degrees(theta))
