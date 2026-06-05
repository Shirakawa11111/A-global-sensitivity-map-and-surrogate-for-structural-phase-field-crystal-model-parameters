"""Zero-stress lattice equilibration (task #9) and elastic constants (Phase B-II).

Wang-Huang-Liu (PRB 97, 144112, 2018) framework: measure elastic constants about
a ZERO-STRESS reference, using the relaxed free energy and finite strains.

Step 1 (this module, #9): ``equilibrium_lattice(θ)`` finds the zero-stress lattice
constant a*(θ) by continuously scaling the (square) box — biaxial strain ε — and
minimising the relaxed free-energy density F/A.  This both (a) provides the
zero-stress reference for the strain protocol and (b) cures the box-quantisation
of a* seen in the seeded scan (scaling the box gives a continuous lattice).
The curvature of F/A(ε) at the minimum gives the 2-D area modulus:
    biaxial dilation u(ε) = (C11+C12) ε²  ⇒  C11+C12 = ½ d²(F/A)/dε².

Step 2 (next): uniaxial strain (anisotropic cell) → C11; then C12 = (C11+C12) − C11
and the isotropy check C66 = (C11−C12)/2.  All DIMENSIONLESS.
"""
from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from . import config_b as C
from .model import PeakedXPFCModel, bessel_peak_stats
from .observables import classify_phase, structure_metrics
from .seed import triangular_seed

_X_STAR = bessel_peak_stats()[0]


def _relax_at(theta: Dict[str, float], dx: float, seed: np.ndarray,
              kernel_form: str, relax_kw: Dict):
    kw = dict(C.FIXED_MODEL_PARAMS)                          # a0, m, eta, chi
    kw.update(R=theta["R"], X=theta["X"],
              r0_a0_ratio=theta["r0"] / C.FIXED_MODEL_PARAMS["a0"],
              morphological_constraint_weight=0.0)
    if kernel_form == "gaussian_peak":
        kw["alpha"] = theta["alpha"]
    m = PeakedXPFCModel(shape=seed.shape, dx=dx, n_init=seed,
                        kernel_form=kernel_form, **kw)
    info = m.relax_stabilized(**relax_kw)
    return m, info


def _local_parabola(eps: np.ndarray, fA: np.ndarray, n_fit: int = 5):
    """Fit a parabola to the ``n_fit`` points nearest the minimum (robust to the
    branch curving away from a global parabola at large strain)."""
    imin = int(np.argmin(fA))
    lo = max(0, imin - n_fit // 2)
    hi = min(len(eps), lo + n_fit)
    lo = max(0, hi - n_fit)
    c2, c1, c0 = np.polyfit(eps[lo:hi], fA[lo:hi], 2)
    eps_star = float(-c1 / (2.0 * c2)) if c2 != 0 else float(eps[imin])
    return c2, c1, c0, eps_star, imin


def equilibrium_lattice(theta: Dict[str, float], *, n_cells_x: int = 6,
                        pts_per_cell_x: int = 20, step: float = 0.02, n_half: int = 7,
                        kernel_form: str = "gaussian_peak",
                        relax_kw: Optional[Dict] = None,
                        settle_kw: Optional[Dict] = None) -> Dict:
    """Zero-stress lattice a*(θ) by CONTINUATION (warm-start) biaxial box scan.

    Relax once at ε=0, then sweep ε outward in both directions, each step seeded
    by the previous relaxed field, so the crystal follows one smooth branch.
    A local parabola fit about the F/A minimum gives a* and C11+C12 = curvature.
    """
    th = {**C.REFERENCE_THETA, **theta}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=80000, dt=1e-1)   # initial full relax
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)  # warm-start settle
    k0 = _X_STAR / th["r0"]
    seed, dx0 = triangular_seed(k0, th["psi_bar"], 0.3, n_cells_x, pts_per_cell_x)
    a_seed = 4.0 * np.pi / (np.sqrt(3.0) * k0)
    npts = seed.shape[0] * seed.shape[1]

    m0, info0 = _relax_at(th, dx0, seed, kernel_form, relax_kw)
    n_ref = m0.n.copy()
    data = [(0.0, info0["F_final"] / (npts * dx0 * dx0), m0.check_density_health())]

    for direction in (+1, -1):                              # continuation both ways
        field = n_ref.copy()
        for i in range(1, n_half + 1):
            e = direction * i * step
            dx = dx0 * (1.0 + e)
            kw = dict(C.FIXED_MODEL_PARAMS)
            kw.update(R=th["R"], X=th["X"],
                      r0_a0_ratio=th["r0"] / C.FIXED_MODEL_PARAMS["a0"],
                      morphological_constraint_weight=0.0)
            if kernel_form == "gaussian_peak":
                kw["alpha"] = th["alpha"]
            m = PeakedXPFCModel(shape=field.shape, dx=dx, n_init=field,
                                kernel_form=kernel_form, **kw)
            info = m.relax_stabilized(**settle_kw)
            field = m.n.copy()
            data.append((e, info["F_final"] / (npts * dx * dx), m.check_density_health()))

    data.sort(key=lambda t: t[0])
    eps = np.array([d[0] for d in data])
    fA = np.array([d[1] for d in data])
    c2, c1, c0, eps_star, imin = _local_parabola(eps, fA)
    return dict(
        a_star=float(a_seed * (1.0 + eps_star)),
        eps_star=float(eps_star),
        a_seed=float(a_seed),
        dx0_star=float(dx0 * (1.0 + eps_star)),
        C11_plus_C12=float(c2),
        curvature_ok=bool(c2 > 0),
        at_edge=bool(imin == 0 or imin == len(eps) - 1),    # min not bracketed → widen
        eps=eps.tolist(), fA=fA.tolist(),
        healthy=[bool(d[2]) for d in data],
    )


def _relax_aniso(theta: Dict[str, float], dx: float, dy: float, n_init: np.ndarray,
                 kernel_form: str, relax_kw: Dict):
    kw = dict(C.FIXED_MODEL_PARAMS)
    kw.update(R=theta["R"], X=theta["X"],
              r0_a0_ratio=theta["r0"] / C.FIXED_MODEL_PARAMS["a0"],
              morphological_constraint_weight=0.0)
    if kernel_form == "gaussian_peak":
        kw["alpha"] = theta["alpha"]
    m = PeakedXPFCModel(shape=n_init.shape, dx=dx, n_init=n_init, dy=dy,
                        kernel_form=kernel_form, **kw)
    return m, m.relax_stabilized(**relax_kw)


def _uniaxial_curvature(theta, n_star, dx0, axis, *, step, n_half, kernel_form, settle_kw):
    """Warm-start continuation uniaxial-strain sweep about the zero-stress field.
    Returns the F/A parabola coefficient c2 (uniaxial u=½C·ε² ⇒ C = 2·c2)."""
    npts = n_star.shape[0] * n_star.shape[1]
    m0, info0 = _relax_aniso(theta, dx0, dx0, n_star, kernel_form, settle_kw)
    data = [(0.0, info0["F_final"] / (npts * dx0 * dx0))]
    base = m0.n.copy()
    for direction in (+1, -1):
        field = base.copy()
        for i in range(1, n_half + 1):
            e = direction * i * step
            dx, dy = (dx0 * (1 + e), dx0) if axis == "x" else (dx0, dx0 * (1 + e))
            m, info = _relax_aniso(theta, dx, dy, field, kernel_form, settle_kw)
            field = m.n.copy()
            data.append((e, info["F_final"] / (npts * dx * dy)))
    data.sort(key=lambda t: t[0])
    eps = np.array([d[0] for d in data]); fA = np.array([d[1] for d in data])
    c2, _c1, _c0, _es, imin = _local_parabola(eps, fA)
    return float(c2), bool(imin == 0 or imin == len(eps) - 1)


def elastic_constants(theta: Dict[str, float], *, n_cells_x: int = 6,
                      pts_per_cell_x: int = 20, kernel_form: str = "gaussian_peak",
                      uni_step: float = 0.015, uni_nhalf: int = 4,
                      relax_kw: Optional[Dict] = None,
                      settle_kw: Optional[Dict] = None) -> Dict:
    """Dimensionless 2-D elastic constants about the zero-stress reference (#10).

    Biaxial (from equilibrium_lattice) → C11+C12; uniaxial-x → C11, uniaxial-y → C22
    (C11≈C22 is the hexagonal-isotropy check); C12 = (C11+C12) − C11;
    C66 = (C11−C12)/2.  Plus 2-D Young Y=(C11²−C12²)/C11 and Poisson ν=C12/C11.
    """
    th = {**C.REFERENCE_THETA, **theta}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=80000, dt=1e-1)
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)

    eq = equilibrium_lattice(th, n_cells_x=n_cells_x, pts_per_cell_x=pts_per_cell_x,
                             kernel_form=kernel_form, relax_kw=relax_kw, settle_kw=settle_kw)
    C11_plus_C12 = eq["C11_plus_C12"]
    dx0 = eq["dx0_star"]

    k0 = _X_STAR / th["r0"]
    seed, _ = triangular_seed(k0, th["psi_bar"], 0.3, n_cells_x, pts_per_cell_x)
    m_star, _ = _relax_aniso(th, dx0, dx0, seed, kernel_form, relax_kw)
    n_star = m_star.n.copy()

    c2x, ex = _uniaxial_curvature(th, n_star, dx0, "x", step=uni_step, n_half=uni_nhalf,
                                  kernel_form=kernel_form, settle_kw=settle_kw)
    c2y, ey = _uniaxial_curvature(th, n_star, dx0, "y", step=uni_step, n_half=uni_nhalf,
                                  kernel_form=kernel_form, settle_kw=settle_kw)
    C11, C22 = 2.0 * c2x, 2.0 * c2y
    C12 = C11_plus_C12 - C11
    C66 = 0.5 * (C11 - C12)
    Y = (C11 ** 2 - C12 ** 2) / C11 if C11 else float("nan")
    nu = C12 / C11 if C11 else float("nan")
    return dict(
        a_star=eq["a_star"], C11=float(C11), C22=float(C22), C12=float(C12),
        C66=float(C66), C11_plus_C12=float(C11_plus_C12),
        Y2D=float(Y), poisson=float(nu),
        isotropy_err=float(abs(C11 - C22) / abs(C11)) if C11 else float("nan"),
        stable=bool(C11 > 0 and C66 > 0 and C11 > abs(C12)),
        at_edge=bool(ex or ey or eq["at_edge"]),
    )


def shear_modulus(theta: Dict[str, float], *, n_cells_x: int = 6,
                  pts_per_cell_x: int = 18, gamma_span: float = 0.02, n_gamma: int = 9,
                  eq_n_half: int = 5, eq_step: float = 0.025,
                  kernel_form: str = "gaussian_peak",
                  relax_kw: Optional[Dict] = None,
                  settle_kw: Optional[Dict] = None) -> Dict:
    """Direct shear modulus C₆₆ via a simple-shear strain γ (task #12, refinement).

    Applies simple shear x'=x+γy through the model's sheared reciprocal metric
    (``PeakedXPFCModel(shear=γ)``; det F=1 ⇒ area element unchanged) and measures the
    shear energy density both ways:
      • AFFINE   — F/A from the unrelaxed reference field (cross-checks the affine
                   isotropy relation C₆₆=(C₁₁−C₁₂)/2 from ``elastic_constants_affine``);
      • RELAXED  — re-minimise the field at each γ (internal/phonon relaxation at fixed
                   macroscopic shear), giving the physically softer relaxed C₆₆.
    Simple-shear energy density (engineering γ): F/A = f₀ + ½·C₆₆·γ² ⇒ C₆₆ = 2·c₂.
    """
    th = {**C.REFERENCE_THETA, **theta}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=80000, dt=1e-1)
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)

    eq = equilibrium_lattice(th, n_cells_x=n_cells_x, pts_per_cell_x=pts_per_cell_x,
                             step=eq_step, n_half=eq_n_half,
                             kernel_form=kernel_form, relax_kw=relax_kw, settle_kw=settle_kw)
    dx0 = eq["dx0_star"]
    k0 = _X_STAR / th["r0"]
    seed, _ = triangular_seed(k0, th["psi_bar"], 0.3, n_cells_x, pts_per_cell_x)
    m_star, _ = _relax_aniso(th, dx0, dx0, seed, kernel_form, relax_kw)
    n_star = m_star.n.copy()
    npts = n_star.size
    a0 = C.FIXED_MODEL_PARAMS["a0"]

    def _model(gamma: float, n_init: np.ndarray) -> PeakedXPFCModel:
        kw = dict(C.FIXED_MODEL_PARAMS)
        kw.update(R=th["R"], X=th["X"], r0_a0_ratio=th["r0"] / a0,
                  morphological_constraint_weight=0.0)
        if kernel_form == "gaussian_peak":
            kw["alpha"] = th["alpha"]
        return PeakedXPFCModel(shape=n_star.shape, dx=dx0, n_init=n_init, dy=dx0,
                               shear=gamma, kernel_form=kernel_form, **kw)

    # affine: deterministic, evaluate on a symmetric grid
    gammas = np.linspace(-gamma_span, gamma_span, n_gamma)
    fA_aff = [_model(g, n_star).free_energy() / (npts * dx0 * dx0) for g in gammas]

    # relaxed: WARM-START continuation outward from γ=0 (each step seeded by the previous
    # relaxed field) so the crystal follows one smooth branch; independent restarts from
    # n_star scatter at large γ (partial slip finds lower sheared states → biased-low C66).
    step = gamma_span / (n_gamma // 2)
    nhalf = n_gamma // 2
    base = _model(0.0, n_star)
    base.relax_stabilized(**settle_kw)
    n_base = base.n.copy()
    rel = {0.0: base.free_energy() / (npts * dx0 * dx0)}
    for direction in (+1, -1):
        field = n_base.copy()
        for i in range(1, nhalf + 1):
            g = direction * i * step
            m = _model(g, field)
            info = m.relax_stabilized(**settle_kw)
            field = m.n.copy()
            rel[g] = info["F_final"] / (npts * dx0 * dx0)
    gr = np.array(sorted(rel)); fA_rel = [rel[g] for g in gr]

    c2_aff = float(np.polyfit(gammas, np.array(fA_aff), 2)[0])
    c2_rel, *_ = _local_parabola(gr, np.array(fA_rel), n_fit=min(5, n_gamma))  # inner-point fit
    return dict(
        C66_shear_affine=2.0 * c2_aff, C66_shear_relaxed=2.0 * c2_rel,
        gammas=gammas.tolist(), fA_affine=fA_aff,
        gammas_relaxed=gr.tolist(), fA_relaxed=fA_rel,
        a_star=eq["a_star"],
    )


def elastic_constants_affine(theta: Dict[str, float], *, n_cells_x: int = 6,
                             pts_per_cell_x: int = 18, eps_span: float = 0.02,
                             n_eps: int = 9, eq_n_half: int = 5, eq_step: float = 0.025,
                             kernel_form: str = "gaussian_peak",
                             relax_kw: Optional[Dict] = None,
                             settle_kw: Optional[Dict] = None) -> Dict:
    """AFFINE (unrelaxed) 2-D elastic tensor about the zero-stress reference.

    Strains the relaxed reference field WITHOUT re-relaxing, so no defect
    restructuring can occur (the free-relaxed uniaxial sweep gives spurious C22<0;
    see docs/B2_FINDINGS.md G2).  Clean, isotropic, and cheap — only free_energy
    evaluations after a single reference relaxation, so it scales to the Sobol
    sweep.  Upper bound on stiffness (internal relaxation softens it ~2×); also
    returns the RELAXED bulk modulus K from the biaxial continuation.
    """
    th = {**C.REFERENCE_THETA, **theta}
    relax_kw = relax_kw or dict(tol=1e-8, max_steps=80000, dt=1e-1)
    settle_kw = settle_kw or dict(tol=1e-9, max_steps=30000, dt=1e-1)

    eq = equilibrium_lattice(th, n_cells_x=n_cells_x, pts_per_cell_x=pts_per_cell_x,
                             step=eq_step, n_half=eq_n_half,
                             kernel_form=kernel_form, relax_kw=relax_kw, settle_kw=settle_kw)
    dx0 = eq["dx0_star"]
    k0 = _X_STAR / th["r0"]
    seed, _ = triangular_seed(k0, th["psi_bar"], 0.3, n_cells_x, pts_per_cell_x)
    m_star, info_star = _relax_aniso(th, dx0, dx0, seed, kernel_form, relax_kw)
    n_star = m_star.n.copy()
    npts = n_star.size
    a0 = C.FIXED_MODEL_PARAMS["a0"]
    sm = structure_metrics(n_star, dx0)             # A_s, hex6 at zero-stress
    ph = classify_phase(sm)
    f0 = info_star["F_final"] / (npts * dx0 * dx0)  # free-energy density

    def _c2(mode: str) -> float:
        eps = np.linspace(-eps_span, eps_span, n_eps)
        fA = []
        for e in eps:
            if mode == "biaxial":
                dx, dy = dx0 * (1 + e), dx0 * (1 + e)
            elif mode == "uni_x":
                dx, dy = dx0 * (1 + e), dx0
            else:
                dx, dy = dx0, dx0 * (1 + e)
            kw = dict(C.FIXED_MODEL_PARAMS)
            kw.update(R=th["R"], X=th["X"], r0_a0_ratio=th["r0"] / a0,
                      morphological_constraint_weight=0.0)
            if kernel_form == "gaussian_peak":
                kw["alpha"] = th["alpha"]
            m = PeakedXPFCModel(shape=n_star.shape, dx=dx, n_init=n_star, dy=dy,
                                kernel_form=kernel_form, **kw)
            fA.append(m.free_energy() / (npts * dx * dy))     # NO relaxation (affine)
        return float(np.polyfit(eps, fA, 2)[0])

    C11p12 = _c2("biaxial")                          # 2c2 = 2(C11+C12) ⇒ C11+C12 = c2
    C11, C22 = 2.0 * _c2("uni_x"), 2.0 * _c2("uni_y")  # 2c2 = C11
    C12 = C11p12 - C11
    C66 = 0.5 * (C11 - C12)
    stable = bool(C11 > 0 and C66 > 0 and C11 > abs(C12))
    return dict(
        a_star=eq["a_star"], C11=float(C11), C22=float(C22), C12=float(C12),
        C66=float(C66), C11_plus_C12_affine=float(C11p12),
        Y2D=float((C11 ** 2 - C12 ** 2) / C11) if C11 else float("nan"),
        poisson=float(C12 / C11) if C11 else float("nan"),
        isotropy_err=float(abs(C11 - C22) / abs(C11)) if C11 else float("nan"),
        K_relaxed=float(0.5 * eq["C11_plus_C12"]),   # relaxed bulk modulus (biaxial)
        A_s=float(sm["A_s"]), hex6=float(sm["hex6"]), f0=float(f0),
        stable=stable,
        valid=bool(ph["valid"] and m_star.check_density_health() and stable),
    )
