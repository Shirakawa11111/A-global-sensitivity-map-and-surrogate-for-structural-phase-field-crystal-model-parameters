"""Variance-based (Sobol) sensitivity of perfect-crystal responses to XPFC params
(Phase B-II, task #11).

SALib Saltelli sampling over {r0, R, alpha, psi_bar} (R, alpha log-sampled) within
the Sobol ranges; each sample is evaluated with the affine elastic + zero-stress
protocol (route_b.elastic.elastic_constants_affine); Sobol first/total/second-order
indices per response build the perfect-crystal sensitivity matrix.

Invalid samples (melt / mechanically unstable) carry NaN responses; since the
Saltelli estimator cannot take NaN, invalids are imputed with the response mean and
the valid fraction is reported (clean approaches — feasibility-restricted ranges or
penalised responses — are a later refinement; B-0 showed the box is ~100% feasible
at fixed α/ψ̄, so the invalid fraction should be small).  All DIMENSIONLESS.
"""
from __future__ import annotations

from multiprocessing import Pool
from typing import Dict, List, Optional, Sequence

import numpy as np

from . import config_b as C
from .elastic import elastic_constants_affine
from .gb import gb_energy_csl

RESPONSES = ("a_star", "C11", "C12", "C66", "Y2D", "poisson", "K_relaxed", "A_s", "f0")


def _eval_gb_one(payload) -> Dict:
    names, row, mn, gb_kw = payload
    m, n = mn
    th = _theta(names, row)
    try:
        r = gb_energy_csl(th, m, n, **gb_kw)
        out = dict(gamma_gb=r["gamma_local"], hex6=r["hex6"], a_star=r["a_star"],
                   valid=bool(r["survived"] and r["gamma_local"] > 0), error="")
    except Exception as e:  # noqa: BLE001
        out = dict(gamma_gb=float("nan"), hex6=float("nan"), valid=False,
                   error=f"{type(e).__name__}: {e}")
    for nm in names:
        out[f"theta_{nm}"] = th[nm]
    return out


def evaluate_gb(problem: Dict, X: np.ndarray, mn=(3, 2), *,
                gb_kw: Optional[Dict] = None, n_jobs: int = 4) -> List[Dict]:
    """Evaluate γ_GB(θ_xpfc) at a fixed CSL tilt ``mn`` (default Σ19, θ≈13.2°)."""
    gb_kw = gb_kw or {}
    payloads = [(problem["names"], X[i], mn, gb_kw) for i in range(len(X))]
    if n_jobs <= 1:
        return [_eval_gb_one(p) for p in payloads]
    with Pool(n_jobs) as pool:
        return pool.map(_eval_gb_one, payloads)


def build_problem(params: Sequence[str] = C.PRIMARY_PARAMS) -> Dict:
    names = list(params)
    bounds = []
    for n in names:
        lo, hi = C.PARAM_RANGES[n]
        if n in C.LOG_SAMPLED:                       # sample in log10 space
            bounds.append([float(np.log10(lo)), float(np.log10(hi))])
        else:
            bounds.append([float(lo), float(hi)])
    return {"num_vars": len(names), "names": names, "bounds": bounds}


def sample(problem: Dict, N: int) -> np.ndarray:
    from SALib.sample import saltelli
    return saltelli.sample(problem, N, calc_second_order=True)


def _theta(names, row) -> Dict[str, float]:
    return {n: (float(10 ** x) if n in C.LOG_SAMPLED else float(x))
            for n, x in zip(names, row)}


def _eval_one(payload) -> Dict:
    names, row, ec_kw = payload
    th = _theta(names, row)
    try:
        r = dict(elastic_constants_affine(th, **ec_kw))
        r["error"] = ""
    except Exception as e:  # noqa: BLE001
        r = {k: float("nan") for k in RESPONSES}
        r.update(valid=False, error=f"{type(e).__name__}: {e}")
    for n in names:
        r[f"theta_{n}"] = th[n]
    return r


def evaluate(problem: Dict, X: np.ndarray, *, ec_kw: Optional[Dict] = None,
             n_jobs: int = 4) -> List[Dict]:
    ec_kw = ec_kw or {}
    payloads = [(problem["names"], X[i], ec_kw) for i in range(len(X))]
    if n_jobs <= 1:
        return [_eval_one(p) for p in payloads]
    with Pool(n_jobs) as pool:
        return pool.map(_eval_one, payloads)


def analyze(problem: Dict, rows: List[Dict],
            responses: Sequence[str] = RESPONSES) -> Dict:
    from SALib.analyze import sobol as sobol_analyze
    out: Dict[str, Dict] = {}
    valid = np.array([bool(r.get("valid", True)) for r in rows])
    for resp in responses:
        Y = np.array([r.get(resp, np.nan) for r in rows], float)
        Y[~valid] = np.nan                          # mask INFEASIBLE samples (valid flag),
        finite = np.isfinite(Y)                     # not merely non-finite ones
        if finite.sum() < max(3, int(0.5 * len(Y))):
            out[resp] = dict(skipped=True, valid_frac=float(finite.mean()))
            continue
        Yc = Y.copy()
        Yc[~finite] = float(np.nanmean(Y))          # impute masked with valid-sample mean
        Si = sobol_analyze.analyze(problem, Yc, calc_second_order=True,
                                   print_to_console=False)
        out[resp] = dict(
            S1=np.asarray(Si["S1"]).tolist(), ST=np.asarray(Si["ST"]).tolist(),
            S1_conf=np.asarray(Si["S1_conf"]).tolist(),
            ST_conf=np.asarray(Si["ST_conf"]).tolist(),
            S2=np.asarray(Si["S2"]).tolist(),
            valid_frac=float(finite.mean()),
        )
    out["_names"] = problem["names"]
    return out
