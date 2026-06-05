#!/usr/bin/env python3
"""Fig.7 (honest): γ_GB(θ) two-estimator cross-check → the GB-energy reliable window.

Two INDEPENDENT bulk-reference estimators of the self-referenced γ_GB:
  • γ_robust — 20th-percentile of the lattice-smoothed energy profile;
  • γ_centre — mean over narrow grain-centre windows.
They AGREE only in a narrow window around Σ19 (~13°).  At lower angles the widely-spaced
dislocation strain fields contaminate any feasible-box bulk reference (sign disagreement,
even at >10⁵ grid points / enlarged boxes); at higher angles the boundary premelts.
→ low-angle Read-Shockley is OUTSIDE this mesoscale model's reliable domain; γ_GB is
robustly defined only near Σ19, which is where the production γ_GB Sobol sweep sits.

Run:  python3 scripts/make_fig7_gb_window.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
d = json.load(open(os.path.join(OUT, "read_shockley.json")))
ang = sorted(d["angles"], key=lambda r: r["theta_tilt"])
th = [r["theta_tilt"] for r in ang]
gr = [r["gamma_local"] for r in ang]
gc = [r["gamma_centre"] for r in ang]
surv = [r["survived"] for r in ang]


def agree(r):
    a, b = r["gamma_local"], r["gamma_centre"]
    return a * b > 0 and abs(a - b) / max(abs(a), 1.0) < 0.15


fig, ax = plt.subplots(figsize=(7.0, 4.8))
ax.plot(th, gr, "o-", color="tab:blue", ms=7, label=r"$\gamma$ (percentile bulk ref.)")
ax.plot(th, gc, "s--", color="tab:orange", ms=7, label=r"$\gamma$ (grain-centre bulk ref.)")
# shade the reliable window (both estimators agree AND grain survives)
ok = [r["theta_tilt"] for r in ang if agree(r) and r["survived"]]
if ok:
    ax.axvspan(min(ok) - 1.2, max(ok) + 1.2, color="green", alpha=0.12,
               label="reliable window (estimators agree)")
# mark premelt
pm = [(r["theta_tilt"], r["gamma_local"]) for r in ang if not r["survived"]]
if pm:
    ax.plot([p[0] for p in pm], [p[1] for p in pm], "x", color="crimson", ms=11,
            mew=2.5, label="premelt (no GB)")
for r in ang:
    ax.annotate(f"Σ{r['Sigma']}", (r["theta_tilt"], r["gamma_local"]),
                textcoords="offset points", xytext=(5, 6), fontsize=8)
ax.axhline(0, color="gray", lw=0.7)
ax.set_xlabel("tilt angle θ (deg)")
ax.set_ylabel(r"$\gamma_{GB}$ (dimensionless, self-referenced)")
ax.set_title(r"Grain-boundary energy reliable window — two-estimator cross-check")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
out = os.path.join(OUT, "fig7_gb_reliable_window.png")
fig.savefig(out, dpi=140)
print(f"saved -> {out}")
print("reliable window (deg):", ok)
