#!/usr/bin/env python3
"""CSL GB validation with approach ① (self-referenced local-energy γ).

Relax the Σ7 bicrystal; compare the absolute-subtraction γ (reference-biased) with
the self-referenced local-energy γ_local = ∫(f − f_bulk)/(2·L_GB).  PASS if
γ_local>0 with a localized excess peaked at the GB planes.

Run:  PYTHONPATH=src python3 scripts/diag_gb_csl.py
"""
from __future__ import annotations

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b.gb import gb_energy_csl   # noqa: E402

relax_kw = dict(tol=1e-8, max_steps=50000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=18000, dt=1e-1)

r = gb_energy_csl({}, 2, 1, n_g=3, n_h=3, pts_per_a=8,          # Σ7, θ≈21.8°
                  relax_kw=relax_kw, settle_kw=settle_kw, return_field=True)
print(f"Σ{r['Sigma']}  θ={r['theta_tilt']:.2f}°  a*={r['a_star']:.3f}")
print(f"  γ (absolute subtraction, reference-biased) = {r['gamma']:+.4f}")
print(f"  γ_local (self-referenced, approach ①)      = {r['gamma_local']:+.4f}   "
      f"f_bulk={r['f_bulk']:.4f}")
print(f"  hex6={r['hex6']:.3f}  survived={r['survived']}  valid(γ_local>0)={r['valid']}")

fx = np.array(r["fx"]); dxg = r["dx_grid"]; nx = len(fx)
fig = plt.figure(figsize=(15, 4.6))
ax0 = fig.add_subplot(1, 3, 1); ax1 = fig.add_subplot(1, 3, 2); ax2 = fig.add_subplot(1, 3, 3)
for a_, key, t in zip((ax0, ax1), ("field", "field_single"),
                      (f"bicrystal (relaxed)", "single grain (ref)")):
    f = r[key]
    a_.imshow(f, cmap="viridis", origin="lower", aspect="equal")
    if key == "field":
        a_.axvline(0, color="r", ls=":", lw=1.2); a_.axvline(0.5 * f.shape[1], color="r", ls=":", lw=1.2)
    a_.set_title(t); a_.set_xticks([]); a_.set_yticks([])
xphys = np.arange(nx) * dxg
ax2.plot(xphys, fx, lw=1.5)
ax2.axhline(r["f_bulk"], color="gray", ls="--", lw=1, label="f_bulk (grain interior)")
for xg in (0, 0.5 * nx * dxg):
    ax2.axvline(xg, color="r", ls=":", lw=1.2)
ax2.set_xlabel("x (GB normal)"); ax2.set_ylabel(r"$\langle f \rangle_y(x)$")
ax2.set_title(f"local energy profile  γ_local={r['gamma_local']:+.3f}")
ax2.legend(fontsize=8)
fig.suptitle(f"CSL Σ{r['Sigma']} (θ={r['theta_tilt']:.1f}°) — approach ① self-referenced γ")
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), "..", "outputs", "diag_gb_csl.png")
fig.savefig(out, dpi=130)
print(f"saved -> {out}")
print("PASS if: γ_local>0 and f(x) shows excess localized at the GB planes (red).")
