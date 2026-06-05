#!/usr/bin/env python3
"""Phase B-II perfect-crystal Sobol sweep → sensitivity matrix (task #11).

  PYTHONPATH=src python3 scripts/run_sobol.py --quick --njobs 6          # local plumbing check
  PYTHONPATH=src python3 scripts/run_sobol.py --pilot --njobs 120        # HPC pilot (N=48)
  PYTHONPATH=src python3 scripts/run_sobol.py --full  --njobs 120 --N 256  # HPC production
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import config_b as C                          # noqa: E402
from route_b import sobol as S                             # noqa: E402
from route_b.feasibility import save_csv                   # noqa: E402


def plot_matrix(indices, names, responses, path, kind="ST"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    M = np.full((len(responses), len(names)), np.nan)
    for i, r in enumerate(responses):
        d = indices.get(r, {})
        if not d.get("skipped") and kind in d:
            M[i] = d[kind]
    fig, ax = plt.subplots(figsize=(1.1 * len(names) + 2.5, 0.55 * len(responses) + 2))
    im = ax.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names)
    ax.set_yticks(range(len(responses))); ax.set_yticklabels(responses)
    for i in range(len(responses)):
        for j in range(len(names)):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center",
                        color="w" if M[i, j] < 0.6 else "k", fontsize=8)
    fig.colorbar(im, ax=ax, label=f"total-order Sobol $S_T$" if kind == "ST" else kind)
    ax.set_title("B-II perfect-crystal sensitivity matrix ($S_T$)")
    fig.tight_layout(); fig.savefig(path, dpi=150)
    print(f"[matrix] saved -> {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--njobs", type=int, default=4)
    ap.add_argument("--N", type=int, default=0)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "..", "outputs"))
    args = ap.parse_args()

    problem = S.build_problem()
    if args.full:
        N = args.N or 256
        ec_kw = dict(n_cells_x=6, pts_per_cell_x=18, eq_n_half=5)
        tag = "full"
    elif args.pilot:
        N = args.N or 48
        ec_kw = dict(n_cells_x=6, pts_per_cell_x=18, eq_n_half=4,
                     relax_kw=dict(tol=1e-8, max_steps=60000, dt=1e-1),
                     settle_kw=dict(tol=1e-9, max_steps=18000, dt=1e-1))
        tag = "pilot"
    else:
        N = args.N or 4
        ec_kw = dict(n_cells_x=4, pts_per_cell_x=10, eq_n_half=2, eps_span=0.02, n_eps=7,
                     relax_kw=dict(tol=1e-7, max_steps=8000, dt=1e-1),
                     settle_kw=dict(tol=1e-8, max_steps=5000, dt=1e-1))
        tag = "quick"

    X = S.sample(problem, N)
    print(f"[{tag}] D={problem['num_vars']} ({problem['names']}) N={N} -> {len(X)} samples, "
          f"njobs={args.njobs}")
    rows = S.evaluate(problem, X, ec_kw=ec_kw, n_jobs=args.njobs)
    vf = sum(bool(r.get("valid")) for r in rows) / len(rows)
    print(f"[{tag}] valid fraction = {vf:.1%}")

    os.makedirs(args.outdir, exist_ok=True)
    save_csv(rows, os.path.join(args.outdir, f"sobol_{tag}_samples.csv"))
    idx = S.analyze(problem, rows)
    with open(os.path.join(args.outdir, f"sobol_{tag}_indices.json"), "w") as fh:
        json.dump(idx, fh, indent=2)
    plot_matrix(idx, problem["names"], list(S.RESPONSES),
                os.path.join(args.outdir, f"sobol_{tag}_matrix.png"))

    print("\nTotal-order Sobol S_T  (response × param):")
    print("response   " + " ".join(f"{n:>8}" for n in problem["names"]) + "   valid")
    for r in S.RESPONSES:
        d = idx.get(r, {})
        if d.get("skipped"):
            print(f"{r:10} skipped (valid_frac={d['valid_frac']:.2f})")
        else:
            print(f"{r:10} " + " ".join(f"{v:>8.2f}" for v in d["ST"]) + f"   {d['valid_frac']:.2f}")


if __name__ == "__main__":
    main()
