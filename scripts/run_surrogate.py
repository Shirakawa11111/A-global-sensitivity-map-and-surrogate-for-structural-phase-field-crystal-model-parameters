#!/usr/bin/env python3
"""Ensemble surrogate (per-response best GP/RF, GP noise-floored) + model comparison +
PCE↔Saltelli Sobol cross-check + inverse-calibration demo (B-IV).

Outputs: outputs/fig5_surrogate_comparison.png, outputs/surrogate_comparison.json.

Run:  PYTHONPATH=src python3 scripts/run_surrogate.py
"""
from __future__ import annotations

import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from route_b import config_b as C                          # noqa: E402
from route_b.elastic import elastic_constants_affine       # noqa: E402
from route_b.surrogate import EnsembleSurrogate, calibrate, pce_sobol  # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
PARAMS = ["theta_r0", "theta_R", "theta_alpha", "theta_psi_bar"]
PNAMES = ["r0", "R", "alpha", "psi_bar"]
LOGP = {"R", "alpha"}
RESP = ["a_star", "C11", "C12", "C66", "Y2D", "poisson", "K_relaxed", "A_s", "f0"]
RNG = np.random.default_rng(0)

rows = [r for r in csv.DictReader(open(os.path.join(OUT, "sobol_pilot_samples.csv")))
        if r.get("valid", "True") == "True"]
X = np.array([[float(r[p]) for p in PARAMS] for r in rows])
if len(X) > 400:
    i = RNG.choice(len(X), 400, replace=False); rows = [rows[j] for j in i]; X = X[i]
U = np.zeros_like(X)
for k, nm in enumerate(PNAMES):
    lo, hi = C.PARAM_RANGES[nm]
    if nm in LOGP:
        U[:, k] = 2 * (np.log10(X[:, k]) - np.log10(lo)) / (np.log10(hi) - np.log10(lo)) - 1
    else:
        U[:, k] = 2 * (X[:, k] - lo) / (hi - lo) - 1
Y = {r: np.array([float(x[r]) for x in rows]) for r in RESP}

# ---- ensemble fit (per-response best GP/RF) ----
ens = EnsembleSurrogate(noise_floor=1e-3).fit(X, Y)
sob = json.load(open(os.path.join(OUT, "sobol_pilot_indices.json")))
pce = {r: pce_sobol(U, Y[r]) for r in RESP}

table = {}
print(f"{'response':10} {'GP':>6} {'RF':>6} {'PCE':>6} {'pick':>5}")
for r in RESP:
    g, rf, pc = ens.cv[r]["GP"], ens.cv[r]["RF"], pce[r]["cv_r2"]
    table[r] = dict(GP=g, RF=rf, PCE=pc, pick=ens.choice[r],
                    pce_ST=pce[r]["ST"], saltelli_ST=sob[r]["ST"])
    print(f"{r:10} {g:6.2f} {rf:6.2f} {pc:6.2f} {ens.choice[r]:>5}")

# ---- inverse calibration via ensemble ----
theta_target = dict(r0=1.0 * C.R0_REF, R=1.15 * C.R_REF, alpha=0.85 * C.ALPHA_REF,
                    psi_bar=C.PSI_BAR_REF)
true = elastic_constants_affine(theta_target, n_cells_x=6, pts_per_cell_x=18,
                                relax_kw=dict(tol=1e-8, max_steps=60000, dt=1e-1))
cal = ["poisson", "Y2D", "a_star"]
targets = {r: true[r] for r in cal}
scales = {r: float(Y[r].std()) for r in cal}
xstar = calibrate(ens, targets, scales, [C.PARAM_RANGES[p] for p in PNAMES])
theta_star = dict(zip(PNAMES, xstar))
val = elastic_constants_affine(theta_star, n_cells_x=6, pts_per_cell_x=18,
                               relax_kw=dict(tol=1e-8, max_steps=60000, dt=1e-1))
print("\ninverse calibration (ensemble):")
for r in cal:
    print(f"  {r:9} target={targets[r]:.4f}  θ*={val[r]:.4f}  err={abs(val[r]-targets[r])/(abs(targets[r])+1e-9):.1%}")

# ---- Fig.5: CV R² comparison + PCE↔Saltelli agreement ----
fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13, 4.8))
xpos = np.arange(len(RESP)); w = 0.27
ax0.bar(xpos - w, [table[r]["GP"] for r in RESP], w, label="GP (noise-floored)")
ax0.bar(xpos, [table[r]["PCE"] for r in RESP], w, label="PCE (deg 3)")
ax0.bar(xpos + w, [table[r]["RF"] for r in RESP], w, label="RandomForest")
for i, r in enumerate(RESP):
    ax0.text(i, 1.02, ens.choice[r], ha="center", fontsize=7, color="crimson")
ax0.set_xticks(xpos); ax0.set_xticklabels(RESP, rotation=45, ha="right")
ax0.set_ylabel("5-fold CV R²"); ax0.set_ylim(0, 1.1); ax0.legend(fontsize=8)
ax0.set_title("Surrogate comparison (red = ensemble pick)")

pce_all = np.array([table[r]["pce_ST"] for r in RESP]).ravel()
sal_all = np.array([table[r]["saltelli_ST"] for r in RESP]).ravel()
ax1.scatter(sal_all, pce_all, s=28, alpha=0.7)
lim = [0, max(1.0, pce_all.max(), sal_all.max()) * 1.05]
ax1.plot(lim, lim, "k--", lw=1)
corr = np.corrcoef(sal_all, pce_all)[0, 1]
ax1.set_xlabel("Saltelli $S_T$"); ax1.set_ylabel("PCE $S_T$ (analytic)")
ax1.set_title(f"PCE vs Saltelli Sobol (corr={corr:.3f})")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig5_surrogate_comparison.png"), dpi=150)
with open(os.path.join(OUT, "surrogate_comparison.json"), "w") as fh:
    json.dump({"table": table, "calibration": {r: {"target": targets[r], "achieved": val[r]} for r in cal},
               "pce_saltelli_corr": float(corr)}, fh, indent=2)
print(f"\nsaved -> outputs/fig5_surrogate_comparison.png  (PCE↔Saltelli corr={corr:.3f})")
