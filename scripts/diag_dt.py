#!/usr/bin/env python3
"""B-0 numerical diagnostic: time-step (dt) sweep for the gaussian-peak kernel.

The frozen semi-implicit scheme + dt=1e-7 were tuned in Route A for λ-constrained
MD-mapped fields.  For pure-XPFC perfect-crystal relaxation with the positive
gaussian-peak kernel we must find a dt that (i) keeps the field healthy, (ii)
*descends* in free energy (gradient flow), (iii) conserves the mean, and (iv)
reaches a stable hexagonal equilibrium in a feasible number of steps.

Run:  PYTHONPATH=src python3 scripts/diag_dt.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b.model import PeakedXPFCModel, bessel_peak_stats  # noqa: E402
from route_b.observables import structure_metrics          # noqa: E402
from route_b.seed import triangular_seed                   # noqa: E402

x_star = bessel_peak_stats()[0]
th = C.REFERENCE_THETA
k0 = x_star / th["r0"]
print(f"reference θ={th}")
print(f"k0={k0:.4f}  (seed amplitude 0.3, grid 6 cells × 20 pts)")
print(f"{'dt':>8} {'scheme':>13} {'steps':>6} {'conv':>5} {'dF':>11} "
      f"{'A_s':>7} {'hex6':>6} {'<n>err':>9} {'healthy':>7}")

for scheme in ("semi-implicit", "explicit"):
    for dt in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
        seed, dx = triangular_seed(k0, th["psi_bar"], 0.3, 6, 20)
        m = PeakedXPFCModel(
            shape=seed.shape, dx=dx, n_init=seed, kernel_form="gaussian_peak",
            a0=1.0, R=th["R"], X=th["X"], m=3, eta=0.25, chi=0.5,
            r0_a0_ratio=th["r0"], morphological_constraint_weight=0.0,
            alpha=th["alpha"],
        )
        mean0 = float(m.n.mean())
        try:
            info = m.relax(tol=1e-7, max_steps=20000, dt=dt, scheme=scheme)
        except Exception as e:  # noqa: BLE001
            print(f"{dt:>8.0e} {scheme:>13}  ERROR {type(e).__name__}: {e}")
            continue
        sm = structure_metrics(m.n, dx)
        dF = info["F_final"] - info["F_init"]
        meanerr = abs(float(m.n.mean()) - mean0)
        print(f"{dt:>8.0e} {scheme:>13} {info['steps']:>6} "
              f"{str(info['converged']):>5} {dF:>11.3e} {sm['A_s']:>7.3f} "
              f"{sm['hex6']:>6.3f} {meanerr:>9.2e} "
              f"{str(m.check_density_health()):>7}")
