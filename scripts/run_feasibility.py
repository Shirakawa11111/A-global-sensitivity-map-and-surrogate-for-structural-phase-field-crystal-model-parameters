#!/usr/bin/env python3
"""Phase B-0 feasibility / phase-diagram scan → Ω_valid + Fig.1.

Scans an (r0, R) slice of the parameter space (α, ψ̄, X at reference) — for each θ,
relax a perfect-crystal seed and classify valid/invalid — then writes a CSV and the
Fig.1 phase diagram.  Same code for the local pilot and the HPC full grid.

  PYTHONPATH=src python3 scripts/run_feasibility.py --pilot              # coarse, local
  PYTHONPATH=src python3 scripts/run_feasibility.py --full --njobs 120   # HPC
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                              # noqa: E402
from route_b.feasibility import save_csv, scan, valid_fraction  # noqa: E402


def build_axes(n_r0: int, n_R: int):
    r0_lo, r0_hi = C.PARAM_RANGES["r0"]
    R_lo, R_hi = C.PARAM_RANGES["R"]
    return {
        "r0": list(np.linspace(r0_lo, r0_hi, n_r0)),     # linear
        "R": list(np.geomspace(R_lo, R_hi, n_R)),        # log-sampled
    }


def plot_fig1(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    val = [r for r in rows if r.get("valid")]
    inv = [r for r in rows if not r.get("valid")]
    fig, ax = plt.subplots(figsize=(6.2, 5.0))
    if val:
        sc = ax.scatter([r["theta_r0"] for r in val], [r["theta_R"] for r in val],
                        c=[r["A_s"] for r in val], cmap="viridis", s=90,
                        edgecolor="k", linewidth=0.3, label="valid (crystal)")
        fig.colorbar(sc, ax=ax, label=r"amplitude $A_s$")
    if inv:
        ax.scatter([r["theta_r0"] for r in inv], [r["theta_R"] for r in inv],
                   c="crimson", marker="x", s=55, label="invalid")
    ax.axhline(C.R_REF, color="gray", ls=":", lw=1)
    ax.axvline(C.R0_REF, color="gray", ls=":", lw=1)
    ax.scatter([C.R0_REF], [C.R_REF], marker="*", s=240, color="gold",
               edgecolor="k", zorder=5, label="reference θ")
    ax.set_yscale("log")
    ax.set_xlabel(r"$r_0$ (correlation peak position)")
    ax.set_ylabel(r"$R$ (peak height)")
    ax.set_title(r"B-0 feasibility: $\Omega_{valid}$  ($\alpha=\alpha_{ref},\ \bar\psi=0.18$)")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    print(f"[Fig.1] saved -> {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--njobs", type=int, default=4)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "..", "outputs"))
    args = ap.parse_args()

    if args.full:
        axes = build_axes(15, 15)
        runner_kw = dict(n_cells_x=6, pts_per_cell_x=20, relax_max_steps=80000, relax_dt=1e-1)
        tag = "full"
    else:  # pilot (default)
        axes = build_axes(6, 6)
        runner_kw = dict(n_cells_x=5, pts_per_cell_x=14, relax_max_steps=20000, relax_dt=1e-1)
        tag = "pilot"

    n = len(axes["r0"]) * len(axes["R"])
    print(f"[{tag}] scanning {n} points (r0×R), njobs={args.njobs}, runner={runner_kw}")
    rows = scan(axes, runner_kw=runner_kw, n_jobs=args.njobs)
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, f"feasibility_{tag}.csv")
    png_path = os.path.join(args.outdir, f"fig1_phase_diagram_{tag}.png")
    save_csv(rows, csv_path)
    print(f"[{tag}] valid fraction = {valid_fraction(rows):.1%}  (gate ≥80%)   csv -> {csv_path}")
    plot_fig1(rows, png_path)


if __name__ == "__main__":
    main()
