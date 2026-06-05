#!/usr/bin/env python3
"""Consolidated Route B sensitivity matrix (paper Fig.4): perfect-crystal responses
+ grain-boundary energy, total-order Sobol S_T over {r0, R, alpha, psi_bar}.

Run:  PYTHONPATH=src python3 scripts/make_fig4.py
"""
from __future__ import annotations

import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
# prefer the N=256 production matrix; fall back to the N=128 pilot
_pc_file = ("sobol_full_indices.json"
            if os.path.exists(os.path.join(OUT, "sobol_full_indices.json"))
            else "sobol_pilot_indices.json")
pc = json.load(open(os.path.join(OUT, _pc_file)))
print(f"[fig4] perfect-crystal indices from {_pc_file}")
names = pc["_names"]
pc_resp = ["a_star", "C11", "C12", "C66", "Y2D", "poisson", "K_relaxed", "A_s", "f0"]

rows, labels = [], []
for r in pc_resp:
    rows.append(pc[r]["ST"]); labels.append(r)

# grain-boundary row (if available)
gb_path = os.path.join(OUT, "gb_sobol_indices.json")
if os.path.exists(gb_path):
    gb = json.load(open(gb_path))
    if "gamma_gb" in gb and not gb["gamma_gb"].get("skipped"):
        rows.append(gb["gamma_gb"]["ST"]); labels.append("gamma_GB")

M = np.array(rows, float)
fig, ax = plt.subplots(figsize=(5.6, 0.5 * len(labels) + 2.2))
im = ax.imshow(np.clip(M, 0, 1), aspect="auto", cmap="viridis", vmin=0, vmax=1)
ax.set_xticks(range(len(names))); ax.set_xticklabels(names)
ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels)
for i in range(len(labels)):
    for j in range(len(names)):
        ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center",
                color="w" if M[i, j] < 0.6 else "k", fontsize=8)
if "gamma_GB" in labels:
    ax.axhline(len(pc_resp) - 0.5, color="crimson", lw=1.5)   # perfect-crystal | defect/GB
fig.colorbar(im, ax=ax, label=r"total-order Sobol $S_T$")
ax.set_title("Route B sensitivity matrix\n(perfect-crystal | grain-boundary)")
fig.tight_layout()
out = os.path.join(OUT, "fig4_full_sensitivity_matrix.png")
fig.savefig(out, dpi=150)
print(f"saved -> {out}  ({len(labels)} responses × {len(names)} params)")
