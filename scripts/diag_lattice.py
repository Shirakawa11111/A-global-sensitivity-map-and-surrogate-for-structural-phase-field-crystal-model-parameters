#!/usr/bin/env python3
"""Validate zero-stress lattice equilibration (#9): clean F/A(ε) parabola, sensible
a*, positive (C11+C12), and a preview that the modulus responds to {R, r0}.

Run:  PYTHONPATH=src python3 scripts/diag_lattice.py
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b.elastic import equilibrium_lattice            # noqa: E402

CASES = {
    "reference": {},
    "R x1.5": {"R": 1.5 * C.R_REF},
    "r0 x1.05": {"r0": 1.05 * C.R0_REF},
    "alpha x1.5": {"alpha": 1.5 * C.ALPHA_REF},
}
relax_kw = dict(tol=1e-8, max_steps=60000, dt=1e-1)

print(f"reference: R_ref={C.R_REF:.3f} alpha_ref={C.ALPHA_REF:.3f}  (continuation warm-start)")
print(f"{'case':12} {'a_star':>8} {'eps*':>8} {'C11+C12':>9} {'convex':>7} {'at_edge':>7} {'min(F/A)':>9}")
for name, dth in CASES.items():
    r = equilibrium_lattice(dth, n_cells_x=6, pts_per_cell_x=18, step=0.02, n_half=7,
                            relax_kw=relax_kw,
                            settle_kw=dict(tol=1e-9, max_steps=25000, dt=1e-1))
    print(f"{name:12} {r['a_star']:>8.4f} {r['eps_star']:>+8.4f} "
          f"{r['C11_plus_C12']:>9.2f} {str(r['curvature_ok']):>7} {str(r['at_edge']):>7} "
          f"{min(r['fA']):>9.3f}")
print("\nExpect (with continuation): convex=True for all, at_edge=False (min bracketed), "
      "C11+C12>0 rising with R.")
