#!/usr/bin/env python3
"""Affine (unrelaxed) elastic constants: strain the zero-stress field with NO
relaxation (so no restructuring can occur) and read curvatures of F/A(ε).
Robust isotropy/stability sanity check vs the free-relaxed measurement.

Run:  PYTHONPATH=src python3 scripts/diag_elastic_affine.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b.elastic import _relax_aniso, equilibrium_lattice  # noqa: E402
from route_b.model import PeakedXPFCModel                  # noqa: E402
from route_b.seed import triangular_seed                   # noqa: E402
from route_b.model import bessel_peak_stats                # noqa: E402

x_star = bessel_peak_stats()[0]
th = dict(C.REFERENCE_THETA)
relax_kw = dict(tol=1e-8, max_steps=70000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=20000, dt=1e-1)

# zero-stress reference (relaxed)
eq = equilibrium_lattice(th, n_cells_x=6, pts_per_cell_x=18, relax_kw=relax_kw, settle_kw=settle_kw)
dx0 = eq["dx0_star"]
k0 = x_star / th["r0"]
seed, _ = triangular_seed(k0, th["psi_bar"], 0.3, 6, 18)
m_star, _ = _relax_aniso(th, dx0, dx0, seed, "gaussian_peak", relax_kw)
n_star = m_star.n.copy()
npts = n_star.size


def affine_curvature(mode, eps=np.linspace(-0.02, 0.02, 9)):
    fA = []
    for e in eps:
        if mode == "biaxial":
            dx, dy = dx0 * (1 + e), dx0 * (1 + e)
        elif mode == "uni_x":
            dx, dy = dx0 * (1 + e), dx0
        else:
            dx, dy = dx0, dx0 * (1 + e)
        kw = dict(C.FIXED_MODEL_PARAMS)
        kw.update(R=th["R"], X=th["X"], r0_a0_ratio=th["r0"], alpha=th["alpha"],
                  morphological_constraint_weight=0.0)
        m = PeakedXPFCModel(shape=n_star.shape, dx=dx, n_init=n_star, dy=dy,
                            kernel_form="gaussian_peak", **kw)
        fA.append(m.free_energy() / (npts * dx * dy))      # NO relaxation (affine)
    c2 = np.polyfit(eps, fA, 2)[0]
    return c2


c2_bi = affine_curvature("biaxial")
c2_ux = affine_curvature("uni_x")
c2_uy = affine_curvature("uni_y")
C11_p_C12 = c2_bi                  # biaxial: u=(C11+C12)ε² → curvature 2c2 = 2(C11+C12)
C11, C22 = 2 * c2_ux, 2 * c2_uy    # uniaxial: u=½C11ε² → curvature 2c2 = C11
C12 = C11_p_C12 - C11
C66 = 0.5 * (C11 - C12)
Y = (C11 ** 2 - C12 ** 2) / C11
nu = C12 / C11
print(f"AFFINE (unrelaxed) elastic constants at reference θ (a*={eq['a_star']:.3f}):")
print(f"  C11+C12(biaxial) = {C11_p_C12:8.2f}")
print(f"  C11 = {C11:8.2f}   C22 = {C22:8.2f}   iso_err = {abs(C11-C22)/abs(C11):.4f}")
print(f"  C12 = {C12:8.2f}   C66 = {C66:8.2f}")
print(f"  Y2D = {Y:8.2f}   nu = {nu:.3f}   stable = {C11>0 and C66>0 and C11>abs(C12)}")
print("\n(Affine = upper bound; if C11≈C22>0 and 0<nu<1, the tensor machinery is sound "
      "and the free-relaxed C22<0 was restructuring.)")
