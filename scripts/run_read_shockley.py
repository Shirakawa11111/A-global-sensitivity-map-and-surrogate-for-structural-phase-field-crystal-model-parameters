#!/usr/bin/env python3
"""Task #17 (refinement): low-angle Read-Shockley γ_GB(θ) curve at the reference θ_xpfc.

Sweeps low-angle CSL symmetric-tilt boundaries and tests the canonical low-angle law
    γ(θ) = E₀·θ·(A − ln θ)            (θ in radians)
which a discrete-dislocation GB must obey while the cores stay isolated.  Linearised as
γ/θ = E₀A − E₀·ln θ (linear in ln θ) → slope = −E₀, intercept = E₀A.

CSL angles (m,n): Σ91 6.0°, Σ61 7.3°, Σ37 9.4°, Σ19 13.2°, Σ49 16.4° (low-angle, grains
survive); high-angle Σ7 21.8°/Σ13 32.2° premelt (shown for context, excluded from the fit).

Output: outputs/fig7_read_shockley.png + outputs/read_shockley.json.
Run:  PYTHONPATH=src python3 scripts/run_read_shockley.py [--njobs 5]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from joblib import Parallel, delayed
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from route_b.gb import gb_energy_csl   # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
RELAX = dict(tol=1e-8, max_steps=60000, dt=1e-1)
SETTLE = dict(tol=1e-9, max_steps=18000, dt=1e-1)
# low-angle (fit) then high-angle (context, premelt).  BIGGER boxes (n_h=3) so the grain
# interiors are true bulk beyond the low-angle dislocation strain-field decay length.
LOW = [(5, 4), (4, 3), (3, 2), (5, 3)]              # 7.3, 9.4, 13.2, 16.4 deg
HIGH = [(2, 1), (3, 1)]                             # 21.8, 32.2 deg (premelt)
N_G, N_H, PPA = 2, 3, 10


def _one(mn):
    m, n = mn
    r = gb_energy_csl({}, m, n, n_g=N_G, n_h=N_H, pts_per_a=PPA,
                      relax_kw=RELAX, settle_kw=SETTLE, return_field=True)
    r.pop("field", None); r.pop("field_single", None)   # drop big 2-D arrays
    return r                                             # keep fx/fd_sum/npts for offline re-tune


def read_shockley_fit(theta_rad, gamma):
    """Fit γ = E₀θ(A − ln θ); return (E0, A, theta_dense, gamma_dense)."""
    z = np.log(theta_rad)
    y = np.array(gamma) / theta_rad
    s, b = np.polyfit(z, y, 1)              # y = s·z + b
    E0 = -s
    A = b / E0
    td = np.linspace(theta_rad.min() * 0.6, theta_rad.max() * 1.15, 200)
    gd = E0 * td * (A - np.log(td))
    return float(E0), float(A), td, gd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--njobs", type=int, default=5)
    args = ap.parse_args()

    cases = LOW + HIGH
    res = Parallel(n_jobs=args.njobs)(delayed(_one)(mn) for mn in cases)
    res.sort(key=lambda r: r["theta_tilt"])
    print(f"{'Σ':>4} {'θ_deg':>7} {'γ_robust':>9} {'γ_centre':>9} {'hex6':>6} {'survived':>8}")
    for r in res:
        print(f"Σ{r['Sigma']:<3d} {r['theta_tilt']:7.2f} {r['gamma_local']:+9.3f} "
              f"{r.get('gamma_centre', float('nan')):+9.3f} {r['hex6']:6.3f} {str(r['survived']):>8}")

    # fit Read-Shockley to LOW-angle survivors with γ>0
    fit_pts = [r for r in res if r["survived"] and r["gamma_local"] > 0
               and r["theta_tilt"] <= 17.0]
    th_deg = np.array([r["theta_tilt"] for r in fit_pts])
    th_rad = np.radians(th_deg)
    g = np.array([r["gamma_local"] for r in fit_pts])
    E0, A, td, gd = read_shockley_fit(th_rad, g)
    gd_pred = E0 * th_rad * (A - np.log(th_rad))
    ss_res = np.sum((g - gd_pred) ** 2); ss_tot = np.sum((g - g.mean()) ** 2)
    R2 = 1.0 - ss_res / ss_tot if ss_tot else float("nan")
    print(f"\nRead-Shockley fit (n={len(fit_pts)}): E0={E0:.2f}  A={A:.2f}  R²={R2:.3f}")

    fig, ax = plt.subplots(figsize=(6.6, 4.8))
    ax.plot(np.degrees(td), gd, "-", color="tab:blue", lw=1.6,
            label=f"Read-Shockley fit (R²={R2:.3f})")
    ax.plot(th_deg, g, "o", color="tab:blue", ms=8, label="low-angle CSL (fit)")
    hi = [r for r in res if r not in fit_pts]
    if hi:
        ax.plot([r["theta_tilt"] for r in hi], [r["gamma_local"] for r in hi],
                "s", color="tab:red", ms=7, label="high-angle (premelt, excl.)")
    for r in res:
        ax.annotate(f"Σ{r['Sigma']}", (r["theta_tilt"], r["gamma_local"]),
                    textcoords="offset points", xytext=(5, 5), fontsize=8)
    ax.axhline(0, color="gray", lw=0.7)
    ax.set_xlabel("tilt angle θ (deg)")
    ax.set_ylabel(r"$\gamma_{GB}$ (dimensionless, self-referenced)")
    ax.set_title(r"Low-angle Read-Shockley $\gamma_{GB}(\theta)$ at reference $\theta_{xpfc}$")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig7_read_shockley.png"), dpi=140)
    with open(os.path.join(OUT, "read_shockley.json"), "w") as fh:
        json.dump(dict(E0=E0, A=A, R2=R2, angles=res), fh, indent=2)
    print("saved -> outputs/fig7_read_shockley.png")


if __name__ == "__main__":
    main()
