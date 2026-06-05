#!/usr/bin/env python3
"""Validate elastic constants (#10) + regression-check anchor parity after the
anisotropic-cell model changes.

Run:  PYTHONPATH=src python3 scripts/diag_elastic.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b._vendor_route_a.sc_ch_model import SCCHModel  # noqa: E402
from route_b.elastic import elastic_constants              # noqa: E402
from route_b.model import PeakedXPFCModel                  # noqa: E402

# --- regression: isotropic free_energy + kernels still match the vendored anchor ---
shape, dx = (48, 48), 0.05
common = dict(a0=1.0, R=7.255, X=2.5, m=3, eta=0.25, chi=0.5, r0_a0_ratio=1.22604)
ref = SCCHModel(shape=shape, dx=dx, n_init=np.zeros(shape), **common)
pk = PeakedXPFCModel(shape=shape, dx=dx, n_init=np.zeros(shape), kernel_form="bessel", **common)
test = np.cos(ref.KX) * 0.1 + 0.18
parity = (np.allclose(ref._C2k, pk._C2k) and
          np.isclose(ref.free_energy(test), pk.free_energy(test)))
print(f"anchor parity after aniso changes: {parity}  (dy default = dx ⇒ dA=dx²)")
assert parity, "REGRESSION: anisotropic changes broke isotropic anchor parity"

# --- elastic constants at reference (adequate resolution 6 cells / 18 pts) ---
relax_kw = dict(tol=1e-8, max_steps=70000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=20000, dt=1e-1)
print(f"\n{'case':10} {'a*':>7} {'C11+C12':>8} {'C11':>8} {'C22':>8} {'C12':>8} "
      f"{'C66':>8} {'Y2D':>8} {'nu':>7} {'iso_err':>8} {'stable':>7}")
for name, dth in {"reference": {}}.items():
    r = elastic_constants(dth, n_cells_x=6, pts_per_cell_x=18, uni_step=0.012, uni_nhalf=3,
                          relax_kw=relax_kw, settle_kw=settle_kw)
    print(f"{name:10} {r['a_star']:>7.3f} {r['C11_plus_C12']:>8.2f} {r['C11']:>8.2f} "
          f"{r['C22']:>8.2f} {r['C12']:>8.2f} {r['C66']:>8.2f} {r['Y2D']:>8.2f} "
          f"{r['poisson']:>7.3f} {r['isotropy_err']:>8.3f} {str(r['stable']):>7}")
print("\nExpect: a*≈1.87, C11+C12≈271 (match lattice diag), C11≈C22 (iso_err small), "
      "stable=True, 0<nu<1.")
