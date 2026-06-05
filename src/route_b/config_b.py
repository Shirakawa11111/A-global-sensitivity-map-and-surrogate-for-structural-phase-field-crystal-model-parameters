"""Route B parameter space, reference point, and feasibility-scan ranges.

Path-B parameter vector θ (DECISIONS L9), all DIMENSIONLESS:
    r0      — correlation peak position / lattice selection  (k₀ = x⋆/r0)
    R       — peak height of Ĉ₂(k₀)
    alpha   — peak width (effective-temperature axis)
    psi_bar — mean field (phase position)
    X       — three-point amplitude (hexagonal-symmetry strength)

Excluded by design: mobility M (μ_d ∝ M analytically; L3) and λ (method knob; L4).
Reference values are anchored to the frozen Bessel kernel (see model.py).
"""
from __future__ import annotations

from typing import Dict, Tuple

from ._vendor_route_a import config as A
from .model import reference_peak_height, curvature_matched_alpha

# --- reference point θ_ref (anchored to the frozen Route A / Paper-1 model) ---
R0_REF: float = A.REFERENCE_XPFC_PARAMS["r0_a0_ratio"] * A.A0_ND      # 1.22604
R_BESSEL_REF: float = A.REFERENCE_XPFC_PARAMS["R"]                    # 7.255 (Bessel prefactor)
# Calibrated 2026-06-03 (scripts/calib_anchor.py): the gaussian-peak kernel needs
# ~2× the Bessel peak height to reproduce the anchor's equilibrium lattice
# (a*≈1.865) and 6-fold order, since it lacks the Bessel kernel's low-k lobe that
# aids crystallisation. (Feasibility-grade box; refine via zero-stress lattice
# equilibration in B-II.)
R_CALIB_FACTOR: float = 2.0
R_REF: float = R_CALIB_FACTOR * reference_peak_height(R_BESSEL_REF)   # anchor-lattice-matched
ALPHA_REF: float = curvature_matched_alpha(R0_REF)                   # curvature-matched width
PSI_BAR_REF: float = A.FIELD_MEAN_TARGET                            # 0.18
X_REF: float = A.REFERENCE_XPFC_PARAMS["X"]                         # 2.5

REFERENCE_THETA: Dict[str, float] = dict(
    r0=R0_REF, R=R_REF, alpha=ALPHA_REF, psi_bar=PSI_BAR_REF, X=X_REF,
)

# --- Sobol / feasibility ranges (DESIGN_DOSSIER §4) ---
# multiplicative ×[lo,hi] for {R, alpha, X} (log-sampled); ±10% linear for r0;
# additive ±0.05 for psi_bar.
# R/α upper bounds tightened 2026-06-03 (was ×[0.5,2.0]): the B-II Sobol pilot showed
# the high-R + high-α corner is ~infeasible (23.5% melt/unstable) and the affine-C12
# differencing destabilises there; tightening keeps the box feasible and the matrix
# clean (r0/psi_bar unchanged — they do not drive infeasibility). See DECISIONS L17.
PARAM_RANGES: Dict[str, Tuple[float, float]] = {
    "r0":      (0.9 * R0_REF, 1.1 * R0_REF),
    "R":       (0.6 * R_REF, 1.4 * R_REF),
    "alpha":   (0.6 * ALPHA_REF, 1.3 * ALPHA_REF),
    "psi_bar": (PSI_BAR_REF - 0.05, PSI_BAR_REF + 0.05),
    "X":       (0.5 * X_REF, 2.0 * X_REF),
}
LOG_SAMPLED = frozenset({"R", "alpha", "X"})

# primary 4-D analysis (DECISIONS P2); X folded in after the pilot if warranted
PRIMARY_PARAMS = ("r0", "R", "alpha", "psi_bar")

# fixed SCCHModel params we do NOT scan
FIXED_MODEL_PARAMS: Dict[str, float] = dict(
    a0=A.A0_ND,
    m=A.REFERENCE_XPFC_PARAMS["m"],
    eta=A.REFERENCE_XPFC_PARAMS["eta"],
    chi=A.REFERENCE_XPFC_PARAMS["chi"],
)

# evolution defaults (frozen)
DT = A.REFERENCE_EVOLUTION_PARAMS["dt"]
MOBILITY = A.REFERENCE_EVOLUTION_PARAMS["mobility"]
RELAX_TOL = A.RELAX_TOL
RELAX_MAX_STEPS = A.REFERENCE_STEPS
