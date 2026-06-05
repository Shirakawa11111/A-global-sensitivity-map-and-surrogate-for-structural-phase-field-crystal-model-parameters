"""Grain-boundary energy γ_GB(θ_tilt) for the XPFC model (Phase B-III).

For a parameter vector θ_xpfc: find the zero-stress lattice a* and bulk free-energy
density f0 (route_b.elastic.equilibrium_lattice), build a synthetic symmetric-tilt
bicrystal at a* (route_b.bicrystal), relax it (λ=0, stabilised integrator,
warm-start), and take the excess over the bulk:

    γ_GB = (F_bicrystal − f0 · Area) / (2 · L_GB)      (two GBs per periodic cell).

DIMENSIONLESS.  Route B targets the *sensitivity* of γ to θ_xpfc, so a constant
construction bias (residual strain at non-CSL angles) does not bias ∂γ/∂θ.
"""
from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from . import config_b as C
from .bicrystal import bicrystal_seed
from .bicrystal_csl import csl_bicrystal
from .elastic import _relax_aniso, equilibrium_lattice
from .model import PeakedXPFCModel
from .observables import structure_metrics


def gb_energy(theta_xpfc: Dict[str, float], theta_tilt_deg: float, *,
              n_cells_x: int = 14, pts_per_cell: int = 16, lam: float = 0.02,
              kernel_form: str = "gaussian_peak", relax_kw: Optional[Dict] = None,
              settle_kw: Optional[Dict] = None, eq_n_half: int = 5, eq_step: float = 0.025,
              return_field: bool = False) -> Dict:
    th = {**C.REFERENCE_THETA, **theta_xpfc}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=120000, dt=1e-1)
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)

    eq = equilibrium_lattice(th, n_cells_x=6, pts_per_cell_x=pts_per_cell,
                             step=eq_step, n_half=eq_n_half, kernel_form=kernel_form,
                             relax_kw=relax_kw, settle_kw=settle_kw)
    a = eq["a_star"]
    f0 = float(min(eq["fA"]))                      # bulk free-energy density at a*

    seed, dx, shape, L_GB = bicrystal_seed(a, th["psi_bar"], theta_tilt_deg,
                                           n_cells_x=n_cells_x, pts_per_cell=pts_per_cell)
    kw = dict(C.FIXED_MODEL_PARAMS)
    kw.update(R=th["R"], X=th["X"], r0_a0_ratio=th["r0"] / C.FIXED_MODEL_PARAMS["a0"],
              morphological_constraint_weight=lam)   # soft pin holds the bicrystal vs grain elimination
    if kernel_form == "gaussian_peak":
        kw["alpha"] = th["alpha"]
    m = PeakedXPFCModel(shape=shape, dx=dx, n_init=seed, kernel_form=kernel_form, **kw)
    info = m.relax_stabilized(**relax_kw)

    area = shape[0] * shape[1] * dx * dx
    F_pfc = m.free_energy(include_constraint=False)    # pure-XPFC energy (exclude pin term)
    gamma = (F_pfc - f0 * area) / (2.0 * L_GB)
    # bulk-quality check: hex6 in grain interiors (mid of each grain region)
    nx = shape[1]
    interior = m.n[:, nx // 4 - nx // 8: nx // 4 + nx // 8]   # middle of grain(+) band
    hex6_bulk = structure_metrics(interior, dx)["hex6"] if interior.size else float("nan")

    out = dict(gamma=float(gamma), a_star=float(a), f0_bulk=f0, L_GB=float(L_GB),
               F_pfc=float(F_pfc), F_total=float(info["F_final"]), area=float(area), dx=float(dx),
               lam=float(lam), theta_tilt=float(theta_tilt_deg),
               converged=bool(info["converged"]),
               healthy=bool(m.check_density_health()), hex6_bulk=float(hex6_bulk),
               valid=bool(m.check_density_health() and gamma > 0))
    if return_field:
        out["field"] = m.n.copy()
    return out


def gb_energy_csl(theta_xpfc: Dict[str, float], m: int, n: int, *,
                  n_g: int = 3, n_h: int = 3, pts_per_a: int = 8,
                  kernel_form: str = "gaussian_peak", relax_kw: Optional[Dict] = None,
                  settle_kw: Optional[Dict] = None, eq_n_half: int = 5, eq_step: float = 0.025,
                  return_field: bool = False) -> Dict:
    """CSL grain-boundary energy: γ = (F_bicrystal − F_single) / (2 L_GB), both in the
    SAME CSL-commensurate box (so grid/orientation/frustration cancel; grains are
    degenerate periodic crystals → the GB is stable, no elimination).  λ=0 (pure XPFC).
    """
    th = {**C.REFERENCE_THETA, **theta_xpfc}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=120000, dt=1e-1)
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)

    eq = equilibrium_lattice(th, n_cells_x=6, pts_per_cell_x=18, step=eq_step,
                             n_half=eq_n_half, kernel_form=kernel_form,
                             relax_kw=relax_kw, settle_kw=settle_kw)
    a = eq["a_star"]
    bi, dx, shape, L_GB, Sigma, theta_deg = csl_bicrystal(
        m, n, a, th["psi_bar"], bicrystal=True, n_g=n_g, n_h=n_h, pts_per_a=pts_per_a)
    sg, *_ = csl_bicrystal(m, n, a, th["psi_bar"], bicrystal=False,
                           n_g=n_g, n_h=n_h, pts_per_a=pts_per_a)

    m_bi, info_bi = _relax_aniso(th, dx, dx, bi, kernel_form, relax_kw)
    m_sg, info_sg = _relax_aniso(th, dx, dx, sg, kernel_form, relax_kw)
    gamma = (info_bi["F_final"] - info_sg["F_final"]) / (2.0 * L_GB)
    # approach ①: self-referenced local-energy GB excess — integrate (f − f_bulk) over the
    # bicrystal's OWN field, with f_bulk the grain-interior plateau → cancels the rotated-
    # reference / grid-orientation bias that drove the absolute-subtraction γ negative.
    fd = m_bi.free_energy_density()
    nxg = fd.shape[1]
    xi = np.arange(nxg)
    fx = fd.mean(axis=0)                          # y-averaged profile f(x) (GBs at x≈0, Lx/2)
    # (a) NARROW grain-centre windows (±5% about Lx/4 & 3Lx/4) — deep bulk, far from the GB
    # strain fields once the box is wide enough (n_h≥3); narrower than the old ±12.5% bands
    # that the widely-spaced low-angle dislocation fields contaminated.
    centre = (((xi > 0.20 * nxg) & (xi < 0.30 * nxg)) |
              ((xi > 0.70 * nxg) & (xi < 0.80 * nxg)))
    f_bulk_centre = float(fd[:, centre].mean())
    # (b) ROBUST alternative: low percentile of the lattice-period-smoothed coarse profile —
    # immune to GB position/width and box size (bulk is the low plateau, GBs are narrow peaks).
    w = max(3, int(round(pts_per_a)))
    ext = np.concatenate([fx[-w:], fx, fx[:w]])
    fc = np.convolve(ext, np.ones(w) / w, mode="same")[w:-w]   # periodic ~1-cell smoothing
    f_bulk_robust = float(np.percentile(fc, 20.0))
    f_bulk = f_bulk_robust                        # primary reference (robust to box geometry)
    gamma_local = float((fd - f_bulk).sum() * dx * dx / (2.0 * L_GB))
    gamma_centre = float((fd - f_bulk_centre).sum() * dx * dx / (2.0 * L_GB))
    sm = structure_metrics(m_bi.n, dx)
    sm_sg = structure_metrics(m_sg.n, dx)
    nmin = float(m_bi.n.min())
    # survived = still crystalline & comparable amplitude to the single grain (no premelt/void);
    # deep troughs (nmin<0) are NORMAL for these high-amplitude crystals, so don't gate on nmin.
    survived = bool(sm["hex6"] > 0.5 and m_bi.check_density_health()
                    and sm["A_s"] > 0.6 * sm_sg["A_s"])
    out = dict(gamma=float(gamma), gamma_local=gamma_local, gamma_centre=gamma_centre,
               f_bulk=f_bulk, f_bulk_centre=f_bulk_centre, f_bulk_robust=f_bulk_robust,
               Sigma=int(Sigma), theta_tilt=float(theta_deg), a_star=float(a),
               L_GB=float(L_GB), F_bi=float(info_bi["F_final"]),
               F_single=float(info_sg["F_final"]), hex6=float(sm["hex6"]), nmin=nmin,
               healthy=bool(m_bi.check_density_health()), survived=survived,
               valid=bool(survived and gamma_local > 0))
    if return_field:
        out["field"] = m_bi.n.copy()
        out["field_single"] = m_sg.n.copy()
        out["fx"] = fx.tolist()                  # y-averaged energy profile (re-tune f_bulk offline)
        out["fd_sum"] = float(fd.sum())          # Σf → γ(f_bulk)=(fd_sum−f_bulk·npts)·dx²/(2 L_GB)
        out["npts"] = int(fd.size)
        out["dx_grid"] = float(dx)
    return out
