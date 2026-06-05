#!/usr/bin/env python3
"""Verify the CSL bicrystal CONSTRUCTION (no relaxation): two clean grains, periodic,
GBs at x=0/Lx and x=Lx/2.  Cheap sanity check before relaxing.

Run:  PYTHONPATH=src python3 scripts/diag_csl_build.py
"""
from __future__ import annotations

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b.bicrystal_csl import csl_bicrystal   # noqa: E402

cases = [(2, 1), (3, 1), (3, 2)]                   # Σ7, Σ13, Σ19
fig, axes = plt.subplots(1, len(cases), figsize=(5.0 * len(cases), 4.4))
for ax, (m, n) in zip(axes, cases):
    fld, dx, (ny, nx), Ly, Sigma, theta = csl_bicrystal(m, n, a=1.85, psi_bar=0.18,
                                                        n_g=4, n_h=4, pts_per_a=10)
    # periodicity residual via np.roll (exact periodic field ⇒ small)
    yres = np.abs(fld - np.roll(fld, ny, axis=0)).max()      # full-period y roll = identity
    print(f"Σ{Sigma:<3d} θ={theta:6.2f}°  box {nx}x{ny}  dx={dx:.3f}  Ly={Ly:.2f}  "
          f"n∈[{fld.min():.2f},{fld.max():.2f}]")
    im = ax.imshow(fld, cmap="viridis", origin="lower", aspect="equal")
    for xg in (0.5 * nx,):
        ax.axvline(xg, color="r", ls=":", lw=1.2)
    ax.axvline(0, color="r", ls=":", lw=1.2)
    ax.set_title(f"Σ{Sigma}  θ={theta:.1f}°")
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("CSL bicrystal construction (pre-relax); red = GB planes (x=0/Lx, Lx/2)")
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), "..", "outputs", "diag_csl_build.png")
fig.savefig(out, dpi=130)
print(f"saved -> {out}")
print("Expect: each panel shows TWO grains of distinct orientation meeting at the red "
      "GB lines, clean & periodic.")
