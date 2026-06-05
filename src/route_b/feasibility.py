"""Feasibility / phase-diagram scan over the XPFC parameter space (Phase B-0).

For each θ on a grid: relax a perfect-crystal seed (pure XPFC, λ=0, stabilised
integrator) and classify valid/invalid (forms a hexagonal crystal, not melted).
The set of valid θ defines Ω_valid — the physical domain for the Sobol scan.

Parallel via multiprocessing; the SAME code runs local pilots (n_jobs≈4) and the
HPC full grid (n_jobs≈120).  All quantities DIMENSIONLESS.
"""
from __future__ import annotations

import csv
import itertools
from multiprocessing import Pool
from typing import Dict, List, Sequence

from .runner import XPFCRunner


def _eval_one(payload) -> Dict:
    """Worker: relax + classify one θ (top-level so multiprocessing can pickle it)."""
    theta, runner_kw = payload
    try:
        res = XPFCRunner(**runner_kw).run_perfect_crystal(theta)
        row = res.row()
        row["error"] = ""
    except Exception as e:  # noqa: BLE001 — a pathological θ must not kill the scan
        row = {f"theta_{k}": v for k, v in theta.items()}
        row.update(valid=False, melted=False, hexagonal=False, healthy=False,
                   A_s=float("nan"), a_star=float("nan"), hex6=float("nan"),
                   k_peak=float("nan"), f0=float("nan"), error=f"{type(e).__name__}: {e}")
    return row


def scan(param_axes: Dict[str, Sequence[float]], *,
         fixed: Dict[str, float] | None = None,
         runner_kw: Dict | None = None, n_jobs: int = 4) -> List[Dict]:
    """Full-factorial scan over ``param_axes`` (Cartesian product), ``fixed`` θ keys
    held constant.  Returns one metric row per grid point."""
    fixed = fixed or {}
    runner_kw = runner_kw or {}
    names = list(param_axes)
    payloads = []
    for combo in itertools.product(*(param_axes[n] for n in names)):
        theta = {**fixed, **dict(zip(names, combo))}
        payloads.append((theta, runner_kw))
    if n_jobs <= 1:
        return [_eval_one(p) for p in payloads]
    with Pool(n_jobs) as pool:
        return pool.map(_eval_one, payloads)


def save_csv(rows: List[Dict], path: str) -> None:
    if not rows:
        return
    keys: List[str] = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def valid_fraction(rows: List[Dict]) -> float:
    """Fraction of scanned points classified valid (the B-0 acceptance gate ≥0.8)."""
    if not rows:
        return 0.0
    return sum(1 for r in rows if r.get("valid")) / len(rows)
