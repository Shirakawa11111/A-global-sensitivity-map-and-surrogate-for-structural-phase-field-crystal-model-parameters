"""XPFCRunner — map a parameter vector θ to a relaxed XPFC run + observables.

B-0 / B-II: perfect-crystal subspace — synthetic single-mode seed, λ=0 (pure XPFC,
no morphological constraint since there is no MD-mapped field to pin to).
Defect / GB subspaces (B-III) will add ``run_case()`` that seeds from the Route A
K3/R2/P3-mapped field with λ=0.01.

θ keys (missing keys fall back to config_b.REFERENCE_THETA):
    r0, R, alpha, psi_bar, X.   All DIMENSIONLESS.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict

from . import config_b as C
from .model import PeakedXPFCModel, bessel_peak_stats
from .observables import classify_phase, structure_metrics
from .seed import triangular_seed


@dataclass
class XPFCResult:
    theta: Dict[str, float]
    converged: bool
    steps: int
    F_init: float
    F_final: float
    f0: float            # free-energy density (dimensionless)
    A_s: float
    a_star: float
    k_peak: float
    hex6: float
    ring_frac: float
    valid: bool
    melted: bool
    hexagonal: bool
    healthy: bool
    grid: tuple = field(default=())

    def row(self) -> Dict[str, float]:
        """Flat dict for CSV/dataframe storage."""
        d = {f"theta_{k}": v for k, v in self.theta.items()}
        for k in ("converged", "steps", "F_init", "F_final", "f0", "A_s",
                  "a_star", "k_peak", "hex6", "ring_frac", "valid", "melted",
                  "hexagonal", "healthy"):
            d[k] = getattr(self, k)
        d["ny"], d["nx"] = (self.grid + (0, 0))[:2]
        return d


class XPFCRunner:
    """Build → relax → measure, for one θ on the perfect-crystal subspace."""

    def __init__(self, kernel_form: str = "gaussian_peak",
                 n_cells_x: int = 6, pts_per_cell_x: int = 24,
                 seed_amplitude: float = 0.3, relax_tol: float = 1e-8,
                 relax_max_steps: int = 100000, relax_dt: float = 1e-1) -> None:
        self.kernel_form = kernel_form
        self.n_cells_x = n_cells_x
        self.pts_per_cell_x = pts_per_cell_x
        self.seed_amplitude = seed_amplitude
        self.relax_tol = relax_tol
        self.relax_max_steps = relax_max_steps
        self.relax_dt = relax_dt          # stabilised integrator allows large dt
        self._x_star = bessel_peak_stats()[0]

    def run_perfect_crystal(self, theta: Dict[str, float]) -> XPFCResult:
        th = {**C.REFERENCE_THETA, **theta}
        k0 = self._x_star / th["r0"]
        seed, dx = triangular_seed(k0, th["psi_bar"], self.seed_amplitude,
                                   self.n_cells_x, self.pts_per_cell_x)

        kwargs = dict(C.FIXED_MODEL_PARAMS)              # a0, m, eta, chi
        kwargs.update(R=th["R"], X=th["X"],
                      r0_a0_ratio=th["r0"] / C.FIXED_MODEL_PARAMS["a0"],
                      morphological_constraint_weight=0.0)
        if self.kernel_form == "gaussian_peak":
            kwargs["alpha"] = th["alpha"]

        model = PeakedXPFCModel(shape=seed.shape, dx=dx, n_init=seed,
                                kernel_form=self.kernel_form, **kwargs)
        info = model.relax_stabilized(tol=self.relax_tol,
                                      max_steps=self.relax_max_steps,
                                      dt=self.relax_dt)
        healthy = model.check_density_health()

        area = seed.shape[0] * seed.shape[1] * dx * dx
        sm = structure_metrics(model.n, dx)
        ph = classify_phase(sm)
        return XPFCResult(
            theta=th, converged=info["converged"], steps=info["steps"],
            F_init=info["F_init"], F_final=info["F_final"],
            f0=info["F_final"] / area, A_s=sm["A_s"], a_star=sm["a_star"],
            k_peak=sm["k_peak"], hex6=sm["hex6"], ring_frac=sm["ring_frac"],
            valid=bool(ph["valid"] and healthy), melted=ph["melted"],
            hexagonal=ph["hexagonal"], healthy=healthy, grid=seed.shape,
        )
