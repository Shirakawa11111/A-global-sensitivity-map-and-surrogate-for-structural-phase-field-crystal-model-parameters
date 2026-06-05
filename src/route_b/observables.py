"""Structure / phase observables for the perfect-crystal subspace (B-0, B-II).

For the feasibility scan we need a robust valid/invalid classifier and a few
dimensionless descriptors of the relaxed field:

  - ``A_s``      : modulation amplitude  std(n − ⟨n⟩)               (melt detector)
  - ``k_peak``   : |k| of the dominant non-DC Fourier mode
  - ``a_star``   : measured lattice constant 4π/(√3 k_peak)
  - ``hex6``     : 6-fold bond-orientational order on the first shell, in [0,1]
                   (|Σ_ring P·e^{6iθ}| / Σ_ring P) — ≈1 triangular, ≈0 liquid,
                   low for square/stripe phases
  - ``ring_frac``: fraction of spectral power concentrated in the first shell

Elastic constants / GB energy come later (B-II / B-III).  All DIMENSIONLESS.
"""
from __future__ import annotations

from typing import Dict

import numpy as np


def structure_metrics(n: np.ndarray, dx: float) -> Dict[str, float]:
    """Compute the dimensionless structure descriptors of a relaxed field ``n``."""
    m = n - float(n.mean())
    A_s = float(m.std())
    ny, nx = n.shape
    P = np.abs(np.fft.fft2(m)) ** 2

    kx = np.fft.fftfreq(nx, d=dx) * 2.0 * np.pi
    ky = np.fft.fftfreq(ny, d=dx) * 2.0 * np.pi
    KX, KY = np.meshgrid(kx, ky)
    Kmag = np.sqrt(KX ** 2 + KY ** 2)

    nondc = Kmag > 1e-9
    total = float(P[nondc].sum())
    if total <= 0.0 or A_s == 0.0:
        return dict(A_s=A_s, k_peak=0.0, a_star=float("inf"), hex6=0.0, ring_frac=0.0)

    Pm = np.where(nondc, P, 0.0)
    iy, ix = np.unravel_index(int(np.argmax(Pm)), Pm.shape)
    k_peak = float(Kmag[iy, ix])
    a_star = float(4.0 * np.pi / (np.sqrt(3.0) * k_peak)) if k_peak > 0 else float("inf")

    ring = nondc & (np.abs(Kmag - k_peak) < 0.15 * k_peak)
    w = P[ring]
    ring_frac = float(w.sum() / total)
    if w.sum() > 0:
        th = np.arctan2(KY[ring], KX[ring])
        hex6 = float(np.abs(np.sum(w * np.exp(6j * th))) / w.sum())
    else:
        hex6 = 0.0

    return dict(A_s=A_s, k_peak=k_peak, a_star=a_star, hex6=hex6, ring_frac=ring_frac)


def classify_phase(metrics: Dict[str, float], *, a_s_min: float = 0.02,
                   hex6_min: float = 0.5) -> Dict[str, bool]:
    """Valid = crystalline (not melted) AND hexagonal AND finite lattice constant.

    Thresholds are heuristic defaults, calibrated in B-0 against the reference
    (clearly valid) and a melted control before the production scan.
    """
    melted = metrics["A_s"] < a_s_min
    hexagonal = metrics["hex6"] >= hex6_min
    valid = (not melted) and hexagonal and np.isfinite(metrics["a_star"])
    return dict(valid=bool(valid), melted=bool(melted), hexagonal=bool(hexagonal))
