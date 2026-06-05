#!/usr/bin/env python3
"""Validate the linearly-stabilised integrator: relax must DESCEND and converge to
the free-energy-landscape minimum amplitude (cross-check vs diag_landscape.py).

Run:  PYTHONPATH=src python3 scripts/diag_stab.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b.model import PeakedXPFCModel, bessel_peak_stats  # noqa: E402
from route_b.observables import structure_metrics          # noqa: E402
from route_b.seed import triangular_grid, triangular_seed  # noqa: E402

x_star = bessel_peak_stats()[0]
th = C.REFERENCE_THETA
k0 = x_star / th["r0"]
eta, chi, psi = 0.25, 0.5, th["psi_bar"]

# landscape A* (single global-amplitude scan) for cross-check
nx, ny, dx = triangular_grid(k0, 6, 20)
xs, ys = np.arange(nx) * dx, np.arange(ny) * dx
X, Y = np.meshgrid(xs, ys)
s3 = np.sqrt(3.0)
G = [(k0, 0.0), (-0.5 * k0, 0.5 * s3 * k0), (-0.5 * k0, -0.5 * s3 * k0)]
modes = sum(np.cos(gx * X + gy * Y) for gx, gy in G)
amps = np.linspace(0.0, 0.7, 71)

print(f"{'R/R_ref':>8} {'dt':>6} {'steps':>6} {'conv':>5} {'dF':>11} "
      f"{'A_s_relax':>9} {'A*_land':>8} {'hex6':>6} {'healthy':>7}")
for Rfac in (1.0, 1.2, 1.4, 1.6):
    R = Rfac * C.R_REF
    # landscape minimum (cross-check)
    ml = PeakedXPFCModel(shape=(ny, nx), dx=dx, n_init=np.zeros((ny, nx)),
                         kernel_form="gaussian_peak", a0=1.0, R=R, X=th["X"], m=3,
                         eta=eta, chi=chi, r0_a0_ratio=th["r0"],
                         morphological_constraint_weight=0.0, alpha=th["alpha"])
    Fs = np.array([ml.free_energy(psi + A * modes) for A in amps])
    A_star = amps[int(np.argmin(Fs))]
    # relax from an over-amplitude seed (0.3) with the stabilised integrator
    for dt in (1e-2, 1e-1):
        seed, _ = triangular_seed(k0, psi, 0.3, 6, 20)
        m = PeakedXPFCModel(shape=seed.shape, dx=dx, n_init=seed,
                            kernel_form="gaussian_peak", a0=1.0, R=R, X=th["X"], m=3,
                            eta=eta, chi=chi, r0_a0_ratio=th["r0"],
                            morphological_constraint_weight=0.0, alpha=th["alpha"])
        info = m.relax_stabilized(tol=1e-8, max_steps=80000, dt=dt)
        sm = structure_metrics(m.n, dx)
        dF = info["F_final"] - info["F_init"]
        print(f"{Rfac:>8.1f} {dt:>6.0e} {info['steps']:>6} "
              f"{str(info['converged']):>5} {dF:>11.3e} {sm['A_s']:>9.3f} "
              f"{A_star:>8.3f} {sm['hex6']:>6.3f} "
              f"{str(m.check_density_health()):>7}")
