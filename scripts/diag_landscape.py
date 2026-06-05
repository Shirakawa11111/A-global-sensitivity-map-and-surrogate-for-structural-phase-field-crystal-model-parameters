#!/usr/bin/env python3
"""B-0 calibration diagnostic: free-energy landscape F(amplitude) vs peak height R.

No time-stepping — just evaluate F on a one-mode triangular field of amplitude A.
Tells us, for each R, whether the equilibrium is liquid (A*≈0) or crystal (A*>0),
and by how much R_ref must rise above the curvature-matched peak height so the
reference θ sits safely in the solid region.

Linear crystallisation criterion (uniform state unstable to the k0 mode):
    Ĉ₂(k₀) = R  >  f''(ψ̄) = 1 − η ψ̄ + χ ψ̄².

Run:  PYTHONPATH=src python3 scripts/diag_landscape.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b.model import PeakedXPFCModel, bessel_peak_stats  # noqa: E402
from route_b.seed import triangular_grid                   # noqa: E402

x_star = bessel_peak_stats()[0]
th = C.REFERENCE_THETA
k0 = x_star / th["r0"]
eta, chi, psi = 0.25, 0.5, th["psi_bar"]
fpp = 1.0 - eta * psi + chi * psi ** 2
print(f"f''(psi_bar={psi}) = {fpp:.4f}   (crystallises when peak height R > f'')")
print(f"R_ref (curvature-matched peak height) = {C.R_REF:.4f}  ->  "
      f"R_ref/f'' = {C.R_REF / fpp:.3f}")
print(f"{'R/R_ref':>8} {'R':>7} {'R/f1prime':>10} {'A*':>6} {'F(0)':>10} "
      f"{'F(A*)':>10} {'phase':>8}")

# fixed grid (k0 from r0_ref); build a base coordinate field once
nx, ny, dx = triangular_grid(k0, 6, 20)
xs = np.arange(nx) * dx
ys = np.arange(ny) * dx
X, Y = np.meshgrid(xs, ys)
s3 = np.sqrt(3.0)
G = [(k0, 0.0), (-0.5 * k0, 0.5 * s3 * k0), (-0.5 * k0, -0.5 * s3 * k0)]
modes = sum(np.cos(gx * X + gy * Y) for gx, gy in G)

amps = np.linspace(0.0, 0.7, 36)
for Rfac in (1.0, 1.2, 1.4, 1.6, 2.0, 3.0):
    R = Rfac * C.R_REF
    model = PeakedXPFCModel(shape=(ny, nx), dx=dx, n_init=np.zeros((ny, nx)),
                            kernel_form="gaussian_peak", a0=1.0, R=R, X=th["X"],
                            m=3, eta=eta, chi=chi, r0_a0_ratio=th["r0"],
                            morphological_constraint_weight=0.0, alpha=th["alpha"])
    Fs = np.array([model.free_energy(psi + A * modes) for A in amps])
    i = int(np.argmin(Fs))
    A_star = amps[i]
    phase = "liquid" if A_star < 1e-9 else "crystal"
    print(f"{Rfac:>8.1f} {R:>7.3f} {R / fpp:>10.3f} {A_star:>6.3f} "
          f"{Fs[0]:>10.4f} {Fs[i]:>10.4f} {phase:>8}")
