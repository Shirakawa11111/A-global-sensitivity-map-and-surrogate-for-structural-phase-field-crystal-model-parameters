"""Surrogate models for the Route B sensitivity study.

- EnsembleSurrogate: per-response best of {GP (Matérn-ARD, RAISED WhiteKernel noise floor
  so it cannot overfit noisy responses like K_relaxed), RandomForest}, chosen by CV R².
- PCE (orthonormal Legendre, regression) → analytic Sobol indices (cross-check vs Saltelli).
- inverse calibration via the chosen surrogate.

All DIMENSIONLESS.  Inputs mapped to the SAMPLING measure (log for R/alpha) before PCE.
"""
from __future__ import annotations

from itertools import product as iproduct
from typing import Callable, Dict, List, Sequence

import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import eval_legendre
from sklearn.ensemble import RandomForestRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel as Cst, Matern, WhiteKernel
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler


def fit_gp(X, y, noise_floor: float = 1e-3):
    """GP with a RAISED WhiteKernel lower bound (regularises noisy responses)."""
    sc = StandardScaler().fit(X)
    k = (Cst(1.0, (1e-3, 1e3))
         * Matern(np.ones(X.shape[1]), nu=2.5, length_scale_bounds=(1e-2, 1e3))
         + WhiteKernel(max(1e-2, noise_floor), (noise_floor, 1e1)))
    gp = GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=4,
                                  alpha=1e-10).fit(sc.transform(X), y)
    return gp, sc


def fit_rf(X, y):
    return RandomForestRegressor(n_estimators=300, random_state=0).fit(X, y)


def _cv_r2(fit_fn: Callable, pred_fn: Callable, X, y, k: int = 5) -> float:
    kf = KFold(k, shuffle=True, random_state=0)
    pred = np.zeros_like(y, dtype=float)
    for tr, te in kf.split(X):
        m = fit_fn(X[tr], y[tr]); pred[te] = pred_fn(m, X[te])
    return float(r2_score(y, pred))


def gp_cv(X, y, noise_floor=1e-3):
    return _cv_r2(lambda a, b: fit_gp(a, b, noise_floor),
                  lambda m, xx: m[0].predict(m[1].transform(xx)), X, y)


def rf_cv(X, y):
    return _cv_r2(fit_rf, lambda m, xx: m.predict(xx), X, y)


class EnsembleSurrogate:
    """Per-response best of GP (noise-floored) / RF, selected by 5-fold CV R²."""

    def __init__(self, noise_floor: float = 1e-3):
        self.noise_floor = noise_floor
        self.models: Dict[str, tuple] = {}
        self.choice: Dict[str, str] = {}
        self.cv: Dict[str, Dict[str, float]] = {}

    def fit(self, X, Y: Dict[str, np.ndarray]):
        for r, y in Y.items():
            g, rf = gp_cv(X, y, self.noise_floor), rf_cv(X, y)
            self.cv[r] = {"GP": g, "RF": rf}
            if g >= rf:
                self.models[r] = ("gp",) + fit_gp(X, y, self.noise_floor); self.choice[r] = "GP"
            else:
                self.models[r] = ("rf", fit_rf(X, y)); self.choice[r] = "RF"
        return self

    def predict(self, r: str, Xq: np.ndarray) -> np.ndarray:
        m = self.models[r]
        return m[1].predict(m[2].transform(Xq)) if m[0] == "gp" else m[1].predict(Xq)


# ---- PCE (orthonormal Legendre on [-1,1]) → analytic Sobol ----
def pce_indices(dim: int, deg: int):
    return [a for a in iproduct(range(deg + 1), repeat=dim) if sum(a) <= deg]


def pce_design(U, idxs):
    cols = []
    for a in idxs:
        b = np.ones(len(U))
        for k in range(U.shape[1]):
            b = b * eval_legendre(a[k], U[:, k]) * np.sqrt(2 * a[k] + 1)
        cols.append(b)
    return np.array(cols).T


def pce_sobol(U, y, deg: int = 3) -> Dict:
    idxs = pce_indices(U.shape[1], deg)
    A = pce_design(U, idxs)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    c2 = c ** 2
    D = sum(c2[k] for k, a in enumerate(idxs) if sum(a) > 0)
    dim = U.shape[1]
    S1 = [sum(c2[k] for k, a in enumerate(idxs) if a[j] > 0 and sum(a) == a[j]) / D
          for j in range(dim)]
    ST = [sum(c2[k] for k, a in enumerate(idxs) if a[j] > 0) / D for j in range(dim)]
    cv = _cv_r2(lambda Xtr, ytr: np.linalg.lstsq(pce_design(Xtr, idxs), ytr, rcond=None)[0],
                lambda coef, Xte: pce_design(Xte, idxs) @ coef, U, y)
    return dict(S1=S1, ST=ST, cv_r2=cv)


def calibrate(ens: EnsembleSurrogate, targets: Dict[str, float],
              scales: Dict[str, float], bounds: Sequence) -> np.ndarray:
    def obj(th):
        thr = th.reshape(1, -1)
        return sum(((ens.predict(r, thr)[0] - t) / scales[r]) ** 2 for r, t in targets.items())
    res = differential_evolution(obj, list(bounds), seed=0, maxiter=60, tol=1e-7, polish=True)
    return res.x
