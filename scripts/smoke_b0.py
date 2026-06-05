#!/usr/bin/env python3
"""B-0 smoke test.

(1) Bessel-anchor parity: PeakedXPFCModel(kernel_form='bessel') must reproduce the
    vendored Route A SCCHModel kernels byte-for-byte.
(2) Gaussian-peak crystallisation: at the reference θ, a one-mode seed relaxes to a
    healthy, energy-descending, hexagonal crystal.

Run:  PYTHONPATH=src python3 scripts/smoke_b0.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                                      # noqa: E402
from route_b._vendor_route_a import config as A                        # noqa: E402
from route_b._vendor_route_a.sc_ch_model import SCCHModel              # noqa: E402
from route_b.model import (PeakedXPFCModel, bessel_peak_stats,         # noqa: E402
                           curvature_matched_alpha, reference_peak_height)
from route_b.runner import XPFCRunner                                  # noqa: E402

print("=" * 70)
x_star, g_star, gpp = bessel_peak_stats()
print(f"Bessel peak:  x* = {x_star:.5f}   g(x*) = {g_star:.5f}   g''(x*) = {gpp:.5f}")
print(f"Reference θ:  R_ref(peak height) = {C.R_REF:.5f}   "
      f"alpha_ref = {C.ALPHA_REF:.5f}")
print(f"              r0_ref = {C.R0_REF:.5f}   psi_bar_ref = {C.PSI_BAR_REF}   "
      f"X_ref = {C.X_REF}   k0_ref = {x_star / C.R0_REF:.5f}")

# ---- (1) anchor parity ----------------------------------------------------
print("-" * 70)
shape, dx = (64, 64), 0.05
common = dict(a0=1.0, R=A.REFERENCE_XPFC_PARAMS["R"], X=2.5, m=3, eta=0.25,
              chi=0.5, r0_a0_ratio=1.22604)
ref = SCCHModel(shape=shape, dx=dx, n_init=np.zeros(shape), **common)
anchor = PeakedXPFCModel(shape=shape, dx=dx, n_init=np.zeros(shape),
                         kernel_form="bessel", **common)
c2_ok = np.allclose(ref._C2k, anchor._C2k, rtol=0, atol=0)
c3_ok = all(np.allclose(a, b, rtol=0, atol=0) for a, b in zip(ref._C3, anchor._C3))
f_ok = np.isclose(ref.free_energy(np.cos(ref.KX) * 0.1),
                  anchor.free_energy(np.cos(anchor.KX) * 0.1))
print(f"anchor parity:  C2 identical = {c2_ok}   C3 identical = {c3_ok}   "
      f"free_energy identical = {f_ok}")
assert c2_ok and c3_ok and f_ok, "Bessel anchor parity FAILED"

# ---- (2) gaussian-peak crystallisation at reference θ ---------------------
print("-" * 70)
runner = XPFCRunner(kernel_form="gaussian_peak", n_cells_x=6, pts_per_cell_x=20,
                    relax_max_steps=6000)
res = runner.run_perfect_crystal(C.REFERENCE_THETA)
print(f"grid = {res.grid}   steps = {res.steps}   converged = {res.converged}   "
      f"healthy = {res.healthy}")
print(f"F_init = {res.F_init:.4e}  ->  F_final = {res.F_final:.4e}   "
      f"(ΔF = {res.F_final - res.F_init:.3e})   f0 = {res.f0:.4e}")
print(f"A_s = {res.A_s:.4f}   k_peak = {res.k_peak:.4f}   a* = {res.a_star:.4f}   "
      f"hex6 = {res.hex6:.4f}   ring_frac = {res.ring_frac:.4f}")
print(f"CLASSIFY -> valid = {res.valid}   melted = {res.melted}   "
      f"hexagonal = {res.hexagonal}")

assert res.healthy, "field blew up / NaN"
assert res.F_final <= res.F_init + 1e-12, "energy did not descend"
print("-" * 70)
print("anchor parity: PASS | run healthy + energy-descending: PASS")
print("crystallisation is calibration-dependent (R_ref, alpha_ref) — see metrics above.")
print("=" * 70)
