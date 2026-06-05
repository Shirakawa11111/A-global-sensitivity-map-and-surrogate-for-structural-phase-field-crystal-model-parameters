#!/usr/bin/env python3
"""γ_GB(θ_xpfc) Sobol at a fixed CSL tilt (default Σ19, θ≈13.2° — the clean low-angle
GB) → defect/grain-boundary sensitivity (B-III).  Compare vs the perfect-crystal
matrix to test "different response types → different parameter rankings".

  PYTHONPATH=src python3 scripts/run_gb_sobol.py --N 16 --njobs 120
"""
from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from route_b import sobol as S                  # noqa: E402
from route_b.feasibility import save_csv        # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=16)
    ap.add_argument("--njobs", type=int, default=8)
    ap.add_argument("--m", type=int, default=3)
    ap.add_argument("--n", type=int, default=2)   # (3,2) = Σ19, θ≈13.2°
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "..", "outputs"))
    args = ap.parse_args()

    problem = S.build_problem()
    X = S.sample(problem, args.N)
    gb_kw = dict(n_g=2, n_h=2, pts_per_a=10,
                 relax_kw=dict(tol=1e-8, max_steps=40000, dt=1e-1),
                 settle_kw=dict(tol=1e-9, max_steps=15000, dt=1e-1))
    print(f"[gb-sobol] D={problem['num_vars']} ({problem['names']}) N={args.N} -> "
          f"{len(X)} samples, tilt Σ(m={args.m},n={args.n}), njobs={args.njobs}")
    rows = S.evaluate_gb(problem, X, mn=(args.m, args.n), gb_kw=gb_kw, n_jobs=args.njobs)
    vf = sum(bool(r.get("valid")) for r in rows) / len(rows)
    print(f"[gb-sobol] valid fraction = {vf:.1%}")

    os.makedirs(args.outdir, exist_ok=True)
    save_csv(rows, os.path.join(args.outdir, "gb_sobol_samples.csv"))
    idx = S.analyze(problem, rows, responses=("gamma_gb",))
    with open(os.path.join(args.outdir, "gb_sobol_indices.json"), "w") as fh:
        json.dump(idx, fh, indent=2)
    d = idx["gamma_gb"]
    if d.get("skipped"):
        print(f"gamma_gb: SKIPPED (valid_frac={d['valid_frac']:.2f} too low)")
    else:
        print("γ_GB total-order S_T:")
        print("  " + "  ".join(f"{nm}={st:.2f}±{c:.2f}"
                                for nm, st, c in zip(problem["names"], d["ST"], d["ST_conf"]))
              + f"   (valid_frac={d['valid_frac']:.2f})")


if __name__ == "__main__":
    main()
