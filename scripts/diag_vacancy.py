#!/usr/bin/env python3
"""B-III-b: vacancy (point defect) in a commensurate crystal — no rotation/CSL issue.
Does the vacancy PERSIST under (conserved) relaxation, and is E_vac > 0?

Run:  PYTHONPATH=src python3 scripts/diag_vacancy.py
"""
from __future__ import annotations

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                       # noqa: E402
from route_b.elastic import _relax_aniso, equilibrium_lattice  # noqa: E402
from route_b.model import PeakedXPFCModel, bessel_peak_stats   # noqa: E402
from route_b.seed import triangular_seed                # noqa: E402

x_star = bessel_peak_stats()[0]
th = dict(C.REFERENCE_THETA)
relax_kw = dict(tol=1e-8, max_steps=60000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=20000, dt=1e-1)

eq = equilibrium_lattice(th, n_cells_x=8, pts_per_cell_x=16, relax_kw=relax_kw, settle_kw=settle_kw)
a = eq["a_star"]
k0_seed = 4.0 * np.pi / (np.sqrt(3.0) * a)               # build crystal exactly at a*
seed, dx = triangular_seed(k0_seed, th["psi_bar"], 0.3, 8, 16)
m_perf, info_perf = _relax_aniso(th, dx, dx, seed, "gaussian_peak", relax_kw)
n_perf = m_perf.n.copy()
F_perf = info_perf["F_final"]

ny, nx = n_perf.shape
yc, xc = ny // 2, nx // 2
Y, X = np.mgrid[0:ny, 0:nx]
sig = (a / dx) / 2.5                                     # vacancy core ~ a/2.5 (pixels)
mask = 0.9 * np.exp(-(((X - xc) ** 2 + (Y - yc) ** 2) / (2.0 * sig ** 2)))
n_vac0 = n_perf * (1.0 - mask) + th["psi_bar"] * mask    # suppress central peak → vacancy
n_vac0 -= (n_vac0.sum() - n_perf.sum()) / n_vac0.size    # CONSERVE ⟨n⟩ vs perfect (valid E_vac)

kw = dict(C.FIXED_MODEL_PARAMS)
kw.update(R=th["R"], X=th["X"], r0_a0_ratio=th["r0"], alpha=th["alpha"],
          morphological_constraint_weight=0.0)
m_vac = PeakedXPFCModel(shape=(ny, nx), dx=dx, n_init=n_vac0, kernel_form="gaussian_peak", **kw)
info_vac = m_vac.relax_stabilized(**relax_kw)
n_vac = m_vac.n.copy()
E_vac = info_vac["F_final"] - F_perf

# persistence: local modulation amplitude at the vacancy site vs bulk (corner)
def amp(field, cy, cx, half=8):
    patch = field[max(0, cy - half):cy + half, max(0, cx - half):cx + half]
    return float(patch.std())

core_amp = amp(n_vac, yc, xc)
bulk_amp = amp(n_vac, ny // 6, nx // 6)
print(f"a*={a:.3f}  E_vac={E_vac:+.4f}  core_amp={core_amp:.3f}  bulk_amp={bulk_amp:.3f}  "
      f"ratio={core_amp / max(bulk_amp, 1e-9):.2f}  healthy={m_vac.check_density_health()}")
print("persists if core_amp << bulk_amp (modulation suppressed at the site); "
      "healed if ratio≈1.")

fig, ax = plt.subplots(1, 2, figsize=(11, 5))
for a_, f, t in zip(ax, (n_perf, n_vac), ("perfect", f"vacancy (E_vac={E_vac:+.3f})")):
    im = a_.imshow(f, cmap="viridis", origin="lower")
    a_.plot(xc, yc, "rx", ms=12, mew=2)
    a_.set_title(t); a_.set_xticks([]); a_.set_yticks([])
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), "..", "outputs", "diag_vacancy.png")
fig.savefig(out, dpi=130)
print(f"saved -> {out}")
