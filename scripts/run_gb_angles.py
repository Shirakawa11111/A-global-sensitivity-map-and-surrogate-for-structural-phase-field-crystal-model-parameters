#!/usr/bin/env python3
"""γ_GB(θ_tilt) across CSL symmetric-tilt angles (Σ19/Σ7/Σ13 = 13.2°/21.8°/32.2°)
at the reference θ_xpfc, via the self-referenced local-energy γ (approach ①).
Validates: all γ>0, grains survive, sensible angle trend (low-angle smaller).

Run:  PYTHONPATH=src python3 scripts/run_gb_angles.py
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b.gb import gb_energy_csl   # noqa: E402

relax_kw = dict(tol=1e-8, max_steps=60000, dt=1e-1)
settle_kw = dict(tol=1e-9, max_steps=18000, dt=1e-1)
cases = [(3, 2), (2, 1), (3, 1)]                  # Σ19 (13.2°), Σ7 (21.8°), Σ13 (32.2°)

res = []
print(f"{'Σ':>4} {'θ_tilt':>7} {'γ_local':>9} {'hex6':>6} {'survived':>8}")
for (m, n) in cases:
    r = gb_energy_csl({}, m, n, n_g=2, n_h=2, pts_per_a=10,
                      relax_kw=relax_kw, settle_kw=settle_kw)
    res.append(r)
    print(f"Σ{r['Sigma']:<3d} {r['theta_tilt']:7.2f} {r['gamma_local']:+9.3f} "
          f"{r['hex6']:6.3f} {str(r['survived']):>8}")

th = [r["theta_tilt"] for r in res]
g = [r["gamma_local"] for r in res]
fig, ax = plt.subplots(figsize=(6.2, 4.6))
ax.plot(th, g, "o-", ms=9)
for r in res:
    ax.annotate(f"Σ{r['Sigma']}", (r["theta_tilt"], r["gamma_local"]),
                textcoords="offset points", xytext=(6, 6))
ax.axhline(0, color="gray", lw=0.8)
ax.set_xlabel("tilt angle θ (deg)")
ax.set_ylabel(r"$\gamma_{GB}$ (dimensionless, self-referenced)")
ax.set_title("γ_GB(θ_tilt) at reference θ_xpfc — CSL symmetric tilt")
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), "..", "outputs", "gb_angle_sweep.png")
fig.savefig(out, dpi=130)
with open(os.path.join(os.path.dirname(__file__), "..", "outputs", "gb_angles.json"), "w") as fh:
    json.dump([{k: v for k, v in r.items() if k not in ("field", "field_single", "fx")}
               for r in res], fh, indent=2)
print(f"saved -> {out}")
print("Expect: all γ>0, survived=True, sensible trend (Read-Shockley: low-angle smaller).")
