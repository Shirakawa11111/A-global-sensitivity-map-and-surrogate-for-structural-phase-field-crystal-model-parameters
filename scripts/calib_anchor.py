#!/usr/bin/env python3
"""B-0 calibration (task #6): match the gaussian-peak kernel to the Bessel anchor.

Relax the CORRECTED Bessel anchor (R=7.255 prefactor) at the reference parameters
to get its equilibrium observables (a*, A_s, hex6, f0) — the calibration target —
then relax the gaussian-peak kernel at several peak heights R to find the value
whose equilibrium crystal matches the anchor.  All λ=0 (perfect crystal), corrected
μ, stabilised integrator.

Run:  PYTHONPATH=src python3 scripts/calib_anchor.py
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                              # noqa: E402
from route_b._vendor_route_a import config as A                # noqa: E402
from route_b.model import PeakedXPFCModel, bessel_peak_stats   # noqa: E402
from route_b.observables import structure_metrics             # noqa: E402
from route_b.seed import triangular_seed                      # noqa: E402

x_star = bessel_peak_stats()[0]
psi, r0, X, eta, chi = 0.18, 1.22604, 2.5, 0.25, 0.5
k0 = x_star / r0
NCX, PTS, DT, TOL, MAXST = 6, 20, 1e-1, 1e-8, 80000


def relax_measure(kernel_form, R, alpha, label):
    seed, dx = triangular_seed(k0, psi, 0.3, NCX, PTS)
    kw = dict(a0=1.0, R=R, X=X, m=3, eta=eta, chi=chi, r0_a0_ratio=r0,
              morphological_constraint_weight=0.0)
    if kernel_form == "gaussian_peak":
        kw["alpha"] = alpha
    m = PeakedXPFCModel(shape=seed.shape, dx=dx, n_init=seed,
                        kernel_form=kernel_form, **kw)
    info = m.relax_stabilized(tol=TOL, max_steps=MAXST, dt=DT)
    sm = structure_metrics(m.n, dx)
    area = seed.shape[0] * seed.shape[1] * dx * dx
    print(f"{label:26} R={R:7.3f} conv={str(info['converged'])[0]} "
          f"steps={info['steps']:6d} dF={info['F_final']-info['F_init']:+.2e} "
          f"A_s={sm['A_s']:.3f} a*={sm['a_star']:.3f} k_peak={sm['k_peak']:.3f} "
          f"hex6={sm['hex6']:.3f} f0={info['F_final']/area:+.4f}")
    return sm


print(f"seed: k0={k0:.4f}  a_seed={4*3.14159/((3**0.5)*k0):.4f}  grid {NCX}x{PTS}")
print("=== ANCHOR (bessel kernel, R=7.255 prefactor, corrected mu) ===")
anchor = relax_measure("bessel", A.REFERENCE_XPFC_PARAMS["R"], None, "bessel anchor")
print("=== GAUSSIAN peak, scan peak height R (alpha=alpha_ref) ===")
for fac in (1.0, 1.3, 1.6, 2.0):
    relax_measure("gaussian_peak", fac * C.R_REF, C.ALPHA_REF, f"gaussian {fac:.1f}xR_ref")
print(f"\nTARGET (anchor): a*={anchor['a_star']:.3f}  A_s={anchor['A_s']:.3f}  "
      f"hex6={anchor['hex6']:.3f}  -> pick gaussian R matching a* (lattice) first.")
