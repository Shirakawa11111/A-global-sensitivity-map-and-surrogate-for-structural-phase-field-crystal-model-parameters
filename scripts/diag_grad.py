#!/usr/bin/env python3
"""Decisive debug: is chemical_potential == δF/δn ?

A conserved gradient flow ∂n/∂t = M∇²μ decreases F only if μ = δF/δn exactly.
We compare the vendored SCCHModel.chemical_potential against a finite-difference
gradient of free_energy, term by term (X=0 → no three-body; X=2.5 → with it),
for both kernels.  δF/δn at site (i,j) = [F(n+h e_ij) − F(n−h e_ij)] / (2h) / dx².

Run:  PYTHONPATH=src python3 scripts/diag_grad.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b.model import PeakedXPFCModel                  # noqa: E402


def check(kernel_form: str, X: float, alpha):
    shape, dx = (16, 16), 0.2
    rng = np.random.default_rng(0)
    n = 0.18 + 0.1 * rng.standard_normal(shape)
    kw = dict(a0=1.0, R=1.0, X=X, m=3, eta=0.25, chi=0.5, r0_a0_ratio=1.226,
              morphological_constraint_weight=0.0)
    if kernel_form == "gaussian_peak":
        kw["alpha"] = alpha
    m = PeakedXPFCModel(shape=shape, dx=dx, n_init=n, kernel_form=kernel_form, **kw)
    mu = m.chemical_potential(n)
    h = 1e-6
    print(f"--- kernel={kernel_form:13s} X={X} ---")
    worst = 0.0
    for (i, j) in [(3, 5), (7, 2), (10, 11), (0, 0), (8, 8)]:
        npl = n.copy(); npl[i, j] += h
        nmi = n.copy(); nmi[i, j] -= h
        fd = (m.free_energy(npl) - m.free_energy(nmi)) / (2 * h) / dx ** 2
        diff = abs(mu[i, j] - fd)
        worst = max(worst, diff)
        print(f"  ({i:2d},{j:2d})  mu={mu[i, j]:+.6f}  fd(dF/dn)={fd:+.6f}  |diff|={diff:.2e}")
    print(f"  worst |mu - dF/dn| = {worst:.2e}   "
          f"{'OK (consistent)' if worst < 1e-3 else 'INCONSISTENT  <-- gradient bug'}")
    return worst


check("gaussian_peak", 0.0, 0.8)
check("gaussian_peak", 2.5, 0.8)
check("bessel", 2.5, None)
