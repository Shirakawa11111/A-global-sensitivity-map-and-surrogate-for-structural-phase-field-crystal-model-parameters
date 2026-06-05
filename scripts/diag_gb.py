#!/usr/bin/env python3
"""Validate B-III GB machinery: γ_GB > 0, localized GBs, healthy, bulk hexagonal.

Run:  PYTHONPATH=src python3 scripts/diag_gb.py
"""
from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b.gb import gb_energy   # noqa: E402

relax_kw = dict(tol=1e-8, max_steps=60000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=20000, dt=1e-1)
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs", "diag_gb_bicrystal.png")

fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
print(f"{'tilt':>6} {'gamma':>9} {'a*':>7} {'hex6_bulk':>10} {'conv':>5} "
      f"{'healthy':>7} {'valid':>6}")
for ax, tilt in zip(axes, (8.0, 15.0)):
    r = gb_energy({}, tilt, n_cells_x=10, pts_per_cell=14,
                  relax_kw=relax_kw, settle_kw=settle_kw, return_field=True)
    print(f"{tilt:>6.1f} {r['gamma']:>9.4f} {r['a_star']:>7.3f} {r['hex6_bulk']:>10.3f} "
          f"{str(r['converged']):>5} {str(r['healthy']):>7} {str(r['valid']):>6}")
    field = r["field"]
    nx = field.shape[1]
    im = ax.imshow(field, cmap="viridis", origin="lower", aspect="equal")
    for xg in (0.25 * nx, 0.75 * nx):
        ax.axvline(xg, color="r", ls=":", lw=1.2)
    ax.set_title(f"tilt {tilt:.0f}°   γ_GB={r['gamma']:.3f}")
    ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("B-III bicrystal (relaxed); red dotted = constructed GB planes")
fig.tight_layout()
fig.savefig(OUT, dpi=130)
print(f"saved -> {OUT}")
print("\nExpect: γ>0, two grains with distinct orientation, excess localized at the "
      "two GB planes, hex6_bulk high (clean grain interiors).")
