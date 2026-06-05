#!/usr/bin/env python3
"""Is a GP surrogate enough? — diagnostic + comparison on the perfect-crystal samples.

(1) GP (Matérn-ARD) CV R² AND the fitted WhiteKernel noise ceiling (1 − noise_level):
    if the ceiling ≈ CV R² for a*/K, those low scores are NOISE-limited, not GP-capacity-
    limited (so a fancier model would not help).
(2) PCE (degree-3 orthonormal Legendre, regression) CV R² + ANALYTIC Sobol indices from
    the coefficients, cross-checked against the Saltelli Sobol (unifies surrogate + SA).
(3) RandomForest CV R² baseline (justifies GP/PCE for low-D smooth responses).

Sampling measure: r0/psi_bar linear, R/alpha log (matches the Saltelli sampling) → map to
[-1,1] accordingly so the Legendre PCE is orthogonal.

Run:  PYTHONPATH=src python3 scripts/run_surrogate_compare.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from itertools import product as iproduct

import numpy as np
from scipy.special import eval_legendre
from sklearn.ensemble import RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel as Cst, Matern, WhiteKernel
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold, cross_val_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from route_b import config_b as C                          # noqa: E402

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

# map to u in [-1,1] in the SAMPLING measure (log for R/alpha)
U = np.zeros_like(X)
for k, nm in enumerate(PNAMES):
    lo, hi = C.PARAM_RANGES[nm]
    if nm in LOGP:
        U[:, k] = 2 * (np.log10(X[:, k]) - np.log10(lo)) / (np.log10(hi) - np.log10(lo)) - 1
    else:
        U[:, k] = 2 * (X[:, k] - lo) / (hi - lo) - 1

DEG = 3
midx = [a for a in iproduct(range(DEG + 1), repeat=4) if 0 < sum(a) <= DEG]
midx = [(0, 0, 0, 0)] + midx                                # include constant


def pce_design(Umat):
    cols = []
    for a in midx:
        b = np.ones(len(Umat))
        for k in range(4):
            b = b * eval_legendre(a[k], Umat[:, k]) * np.sqrt(2 * a[k] + 1)  # orthonormal
        cols.append(b)
    return np.array(cols).T


A = pce_design(U)


def gp_fit(Xtr, ytr):
    sc = StandardScaler().fit(Xtr)
    k = (Cst(1.0, (1e-3, 1e3)) * Matern(np.ones(4), nu=2.5, length_scale_bounds=(1e-2, 1e3))
         + WhiteKernel(1e-3, (1e-8, 1e1)))
    return GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=4,
                                    alpha=1e-10).fit(sc.transform(Xtr), ytr), sc


sob = json.load(open(os.path.join(OUT, "sobol_pilot_indices.json")))
kf = KFold(5, shuffle=True, random_state=0)
print(f"{'response':10} {'GP R²':>6} {'noiseCeil':>9} {'PCE R²':>7} {'RF R²':>6} | "
      f"{'PCE S_T (r0,R,α,ψ̄)':^24} vs {'Saltelli S_T':^22}")
for resp in RESP:
    y = np.array([float(r[resp]) for r in rows])
    if not np.all(np.isfinite(y)):
        continue
    gpp = np.zeros_like(y); pcep = np.zeros_like(y)
    for tr, te in kf.split(X):
        g, s = gp_fit(X[tr], y[tr]); gpp[te] = g.predict(s.transform(X[te]))
        c, *_ = np.linalg.lstsq(A[tr], y[tr], rcond=None); pcep[te] = A[te] @ c
    gp_r2 = r2_score(y, gpp); pce_r2 = r2_score(y, pcep)
    gfull, _ = gp_fit(X, y)
    nl = float(gfull.kernel_.k2.noise_level)               # normalized noise variance
    rf_r2 = cross_val_score(RandomForestRegressor(300, random_state=0), X, y, cv=kf,
                            scoring="r2").mean()
    # PCE analytic Sobol
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    c2 = c ** 2
    D = sum(c2[k] for k, a in enumerate(midx) if sum(a) > 0)
    ST_pce = [sum(c2[k] for k, a in enumerate(midx) if a[j] > 0) / D for j in range(4)]
    ST_sal = sob[resp]["ST"]
    print(f"{resp:10} {gp_r2:6.2f} {1-nl:9.2f} {pce_r2:7.2f} {rf_r2:6.2f} | "
          + " ".join(f"{v:4.2f}" for v in ST_pce) + "  vs  "
          + " ".join(f"{v:4.2f}" for v in ST_sal))
print("\nRead: if noiseCeil≈GP R² (a*/K) → noise-limited (fancier model won't help). "
      "If GP≈PCE≥RF → GP/PCE justified for low-D smooth. PCE S_T ≈ Saltelli S_T → SA cross-checked.")
