#!/usr/bin/env python3
"""Task #12 (refinement): direct shear modulus C₆₆ at the reference θ_xpfc.

Two cross-checks:
  (1) AFFINE shear C₆₆ vs the affine isotropy relation (C₁₁−C₁₂)/2 — should AGREE
      (validates both the 2-D hexagonal in-plane isotropy and the sheared-metric code).
  (2) RELAXED shear C₆₆ < affine — quantifies the internal-relaxation softening the
      affine tensor (used in the Sobol sweep) misses; reports the softening factor.

Output: outputs/fig6_shear_c66.png + outputs/shear_c66.json.
Run:  PYTHONPATH=src python3 scripts/run_shear_c66.py
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from route_b.elastic import elastic_constants_affine, shear_modulus   # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
RELAX = dict(tol=1e-8, max_steps=60000, dt=1e-1)
SETTLE = dict(tol=1e-9, max_steps=20000, dt=1e-1)

ec = elastic_constants_affine({}, n_cells_x=6, pts_per_cell_x=18,
                              relax_kw=RELAX, settle_kw=SETTLE)
C66_iso = 0.5 * (ec["C11"] - ec["C12"])
sh = shear_modulus({}, n_cells_x=6, pts_per_cell_x=18, gamma_span=0.02, n_gamma=9,
                   relax_kw=RELAX, settle_kw=SETTLE)
C66_aff, C66_rel = sh["C66_shear_affine"], sh["C66_shear_relaxed"]

print(f"affine tensor   : C11={ec['C11']:.1f}  C12={ec['C12']:.1f}  "
      f"(C11-C12)/2={C66_iso:.1f}  C66_field={ec['C66']:.1f}")
print(f"shear (affine)  : C66={C66_aff:.1f}   "
      f"[vs (C11-C12)/2={C66_iso:.1f}, rel.diff={abs(C66_aff-C66_iso)/C66_iso:.1%}]")
print(f"shear (relaxed) : C66={C66_rel:.1f}   softening factor={C66_rel/C66_aff:.2f}")

fig, ax = plt.subplots(figsize=(6.4, 4.7))
C66 = {"affine": C66_aff, "relaxed": C66_rel}
for key, gkey, fkey, c in [("affine", "gammas", "fA_affine", "tab:blue"),
                           ("relaxed", "gammas_relaxed", "fA_relaxed", "tab:red")]:
    g = np.array(sh[gkey]); fA = np.array(sh[fkey])
    ax.plot(g, fA - fA.min(), "o", color=c, ms=6)
    gg = np.linspace(g.min(), g.max(), 200)
    ax.plot(gg, 0.5 * C66[key] * gg ** 2, "-", color=c, lw=1.5,
            label=f"{key}  (C₆₆={C66[key]:.0f})")
ax.set_xlabel(r"simple-shear strain $\gamma$")
ax.set_ylabel(r"$\Delta(F/A)$  (dimensionless)")
ax.set_title(r"Direct shear $C_{66}$ at reference $\theta_{xpfc}$ — affine vs relaxed")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig6_shear_c66.png"), dpi=140)
with open(os.path.join(OUT, "shear_c66.json"), "w") as fh:
    json.dump(dict(C11=ec["C11"], C12=ec["C12"], C66_isotropy=C66_iso,
                   C66_field=ec["C66"], C66_shear_affine=C66_aff,
                   C66_shear_relaxed=C66_rel, softening=C66_rel / C66_aff,
                   affine_vs_isotropy_reldiff=abs(C66_aff - C66_iso) / C66_iso,
                   gammas=sh["gammas"], fA_affine=sh["fA_affine"],
                   gammas_relaxed=sh["gammas_relaxed"], fA_relaxed=sh["fA_relaxed"]),
              fh, indent=2)
print(f"\nsaved -> outputs/fig6_shear_c66.png")
