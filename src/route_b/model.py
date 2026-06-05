"""Route B model — XPFC continuum testbed with a *peaked* two-point kernel.

Path B (see ../../DECISIONS.md L9): we upgrade the frozen Route A two-point kernel

    Ĉ₂(k) = −2 R J₁(r₀k)/(r₀k)              (Bessel form; no width parameter)

to an explicit single Gaussian peak with a tunable width α:

    Ĉ₂(k) = R · exp[ −(k − k₀)² / (2 α²) ],   k₀ = x⋆ / r₀

where x⋆ is the position of the crystallising (first positive) peak of the Bessel
kernel.  This exposes the effective-temperature / peak-width axis α that the Bessel
form lacks, while ``kernel_form="bessel"`` reproduces the frozen Route A anchor
exactly (regression-tested in tests/test_smoke.py).

In the Gaussian-peak parameterisation, ``R`` is the **peak height** Ĉ₂(k₀) — NOT
the Bessel prefactor (≈7.255).  The reference values for {R, α} are derived from
the Bessel anchor by :func:`reference_peak_height` and :func:`curvature_matched_alpha`.

All quantities are DIMENSIONLESS — the model is a mesoscale SC-CH testbed
(docs/DESIGN_DOSSIER.md §3).  We report relative / non-dimensional sensitivities,
never absolute energetics.
"""
from __future__ import annotations

from functools import lru_cache
from typing import Tuple

import numpy as np
from scipy import optimize, special
from scipy.fft import fft2, ifft2

from ._vendor_route_a.sc_ch_model import SCCHModel


@lru_cache(maxsize=1)
def bessel_peak_stats() -> Tuple[float, float, float]:
    """Return ``(x⋆, g(x⋆), g''(x⋆))`` for ``g(x) = −2 J₁(x)/x``.

    ``g`` is the shape of the frozen Bessel kernel (Ĉ₂ = R·g(r₀k)); its first
    positive maximum at ``x⋆`` is the crystallising peak.  Used to (i) map
    ``r₀ → k₀ = x⋆/r₀`` and (ii) curvature-match the Gaussian-peak width α.
    """
    g = lambda x: -2.0 * special.j1(x) / x
    res = optimize.minimize_scalar(lambda x: -g(x), bounds=(3.9, 6.5),
                                   method="bounded")
    x_star = float(res.x)
    g_star = float(g(x_star))
    h = 1e-4
    gpp = float((g(x_star + h) - 2.0 * g(x_star) + g(x_star - h)) / h ** 2)
    return x_star, g_star, gpp


def reference_peak_height(R_bessel: float) -> float:
    """Peak height Ĉ₂(k₀) of the frozen Bessel kernel = ``R_bessel · g(x⋆)``.

    This is the path-B reference value for ``R`` (peak-height parameterisation).
    """
    _, g_star, _ = bessel_peak_stats()
    return R_bessel * g_star


def curvature_matched_alpha(r0: float) -> float:
    """Gaussian-peak width α matching the curvature of the Bessel crystallising
    peak at ``k₀`` — the principled path-B reference for α (DECISIONS P6).

    From a 2nd-order match of ``R·exp[−(k−k₀)²/(2α²)]`` to ``R_bessel·g(r₀k)``
    about the peak: ``α² = −g(x⋆) / (g''(x⋆) · r₀²)``.
    """
    _, g_star, gpp = bessel_peak_stats()
    return float(np.sqrt(-g_star / gpp) / r0)


class PeakedXPFCModel(SCCHModel):
    """SC-CH/XPFC model with a switchable two-point correlation kernel.

    Parameters
    ----------
    kernel_form : {"gaussian_peak", "bessel"}
        ``"bessel"`` -> frozen Route A anchor ``Ĉ₂ = −2R J₁(r₀k)/(r₀k)``.
        ``"gaussian_peak"`` (default, path B) -> ``Ĉ₂(k)=R·exp[−(k−k₀)²/(2α²)]``,
        ``k₀ = x⋆/r₀``, with ``R`` interpreted as the peak height.
    alpha : float
        Peak width (required for ``"gaussian_peak"``; ignored for ``"bessel"``).

    All other arguments are forwarded to :class:`SCCHModel` unchanged (so the
    three-point kernel ``X·Jₘ`` and the ideal free energy are identical).
    """

    def __init__(self, *args, kernel_form: str = "gaussian_peak",
                 alpha: float | None = None, dy: float | None = None,
                 shear: float = 0.0, **kwargs) -> None:
        if kernel_form not in {"bessel", "gaussian_peak"}:
            raise ValueError(f"unknown kernel_form: {kernel_form!r}")
        if kernel_form == "gaussian_peak" and alpha is None:
            raise ValueError("alpha is required for kernel_form='gaussian_peak'")
        self.kernel_form = kernel_form
        self.alpha = float(alpha) if alpha is not None else None
        self._x_star = bessel_peak_stats()[0]
        # SCCHModel.__init__ sets self.r0/self.R/self.K2 then calls _build_C2_hat;
        # self.kernel_form/alpha/_x_star are already set above, so the override works.
        super().__init__(*args, **kwargs)
        # Anisotropic-cell + simple-shear support (B-II elastic constants).  dy=None and
        # shear=0 ⇒ byte-identical to the vendored isotropic model (anchor parity kept).
        # Simple shear x'=x+γy maps the reciprocal metric to k=(k_x, k_y−γ·k_x) (det F=1, so
        # the real-space area element dx·dy is unchanged); rebuilding C2/C3 from this sheared
        # (KX,KY) propagates the metric to every k-operator (kernel, the C3 angular term, and
        # the CH Laplacian K2 in the integrator) → a direct RELAXED shear modulus C66.
        self.shear = float(shear)
        self.dy = float(self.dx) if dy is None else float(dy)
        if self.dy != self.dx or self.shear != 0.0:
            kx = np.fft.fftfreq(self.nx, d=self.dx) * 2.0 * np.pi
            ky = np.fft.fftfreq(self.ny, d=self.dy) * 2.0 * np.pi
            KX, KY = np.meshgrid(kx, ky)
            self.KX, self.KY = KX, KY - self.shear * KX
            self.K2 = self.KX ** 2 + self.KY ** 2
            self._C2k = self._build_C2_hat()
            self._C3 = self._build_C3_kernels()

    @property
    def k0(self) -> float:
        """Crystallising wavevector of the peaked kernel (``k₀ = x⋆ / r₀``)."""
        return self._x_star / self.r0

    def _build_C2_hat(self) -> np.ndarray:  # noqa: D401 (override)
        if self.kernel_form == "bessel":
            return super()._build_C2_hat()
        k = np.sqrt(self.K2)
        return self.R * np.exp(-((k - self.k0) ** 2) / (2.0 * self.alpha ** 2))

    # -- corrected chemical potential ------------------------------------
    def chemical_potential(self, n=None):
        """Corrected δF/δn.

        The vendored SCCHModel adds the three-body (C3) contribution with the
        WRONG SIGN: since F₃ = −⅓ Σ_j ∫ n s_j² dA, its functional derivative
        μ_C3 = −⅓ Σ_j [ s_j² + 2·IFFT(conj(Ĉ₃ⱼ)·FFT(n s_j)) ] is NEGATIVE, but
        SCCHModel adds it positively.  In Route A the λ-pin dominates the dynamics
        and masks this; pure-XPFC (λ=0) relaxation does not descend without the
        fix.  Verified against finite differences in scripts/diag_grad.py
        (X=0 already exact; this restores consistency at X≠0).
        """
        if n is None:
            n = self.n
        mu_id = n - 0.5 * self.eta * n ** 2 + (self.chi / 3.0) * n ** 3
        nh = fft2(n)
        mu2 = ifft2(self._C2k * nh).real
        mu3 = np.zeros_like(n)
        if self.X != 0 and self._C3:
            for k3 in self._C3:
                s = ifft2(k3 * nh).real
                mu3 += (s ** 2 + 2.0 * ifft2(np.conj(k3) * fft2(n * s)).real) / 3.0
        mu_pfc = mu_id - mu2 - mu3          # corrected: −mu3 (SCCHModel had +mu3)
        if self.morph_constraint_weight > 0:
            return mu_pfc + (self.morph_constraint_weight
                             * self.constraint_mask * (n - self.n0))
        return mu_pfc

    def free_energy(self, n=None, include_constraint: bool = True) -> float:
        """Free energy with the anisotropic area element dA = dx·dy (the vendored
        SCCHModel hardcodes dx²; for dy=dx this is byte-identical).

        ``include_constraint=False`` returns the pure-XPFC free energy excluding the
        morphological-pin term — used for grain-boundary energy under a soft λ-pin
        (the pin holds the bicrystal against grain elimination; the physical excess
        is the pure-XPFC part).
        """
        if n is None:
            n = self.n
        dA = self.dx * self.dy
        Fid = np.sum(0.5 * n ** 2 - self.eta * n ** 3 / 6 + self.chi * n ** 4 / 12) * dA
        nh = fft2(n)
        F2 = -0.5 * np.sum(n * ifft2(self._C2k * nh).real) * dA
        F3 = 0.0
        if self.X != 0 and self._C3:
            for k3 in self._C3:
                s = ifft2(k3 * nh).real
                F3 += -np.sum(n * s ** 2) * dA / 3.0
        F = Fid + F2 + F3
        if include_constraint and self.morph_constraint_weight > 0:
            F += 0.5 * self.morph_constraint_weight * np.sum(
                self.constraint_mask * (n - self.n0) ** 2) * dA
        return float(F)

    def free_energy_density(self, n=None) -> np.ndarray:
        """Local (pure-XPFC) free-energy DENSITY f(r); ∫ f dA = F_pfc.

        Symmetric splitting of the nonlocal terms: f = [½n²−(η/6)n³+(χ/12)n⁴]
        − ½ n·IFFT(Ĉ₂ n̂) − ⅓ Σ_j n·s_j².  Used for self-referenced grain-boundary
        excess (integrate f − f_bulk over the GB → γ, with f_bulk the grain-interior
        plateau of the SAME field, which cancels grid-orientation / reference bias).
        """
        if n is None:
            n = self.n
        nh = fft2(n)
        f = 0.5 * n ** 2 - self.eta * n ** 3 / 6.0 + self.chi * n ** 4 / 12.0
        f = f - 0.5 * n * ifft2(self._C2k * nh).real
        if self.X != 0 and self._C3:
            for k3 in self._C3:
                s = ifft2(k3 * nh).real
                f = f - n * s ** 2 / 3.0
        return f

    # -- linearly-stabilised (convexity-split) integrator ----------------
    # The frozen SCCHModel semi-implicit scheme treats only the C2 linear part
    # implicitly; for the positive gaussian-peak kernel that is under-damped and
    # does not descend.  We add a constant stabiliser A treated implicitly:
    #     n̂^{n+1} = n̂^n − M dt k² N̂(n^n) / (1 + M dt k² A),   N = δF/δn,
    # which is energy-stable for large dt provided A bounds the linearised
    # operator dμ/dn = f''(n) − Ĉ₂(k).  Over-estimating A only slows convergence.

    def _stabilization(self, safety: float = 2.0, n_cap: float = 2.5) -> float:
        nmax = max(n_cap, 1.5 * float(np.abs(self.n).max()))
        fpp_max = 1.0 + abs(self.eta) * nmax + self.chi * nmax ** 2
        c2_min = float(self._C2k.min())
        return safety * (fpp_max - c2_min) + 1.0

    def evolve_stabilized(self, dt: float, steps: int, mobility: float = 1.0,
                          stab: float | None = None,
                          record_every: int = 0) -> np.ndarray:
        if stab is None:
            stab = self._stabilization()
        fac = mobility * dt * self.K2
        denom = 1.0 + fac * stab
        for s in range(1, steps + 1):
            Nh = fft2(self.chemical_potential(self.n))
            nh = fft2(self.n)
            self.n = ifft2(nh - fac * Nh / denom).real
            if not self.check_density_health():
                break
            if record_every and (s % record_every == 0):
                self.energy_curve.append(self.free_energy())
        self.energy_curve.append(self.free_energy())
        return self.n

    def relax_stabilized(self, tol: float = 1e-7, max_steps: int = 50000,
                         chunk: int = 200, dt: float = 1e-2,
                         mobility: float = 1.0) -> dict:
        """Relax to ``|ΔF|/|F| < tol`` (per chunk) via the stabilised integrator.

        Recomputes the stabiliser each chunk from the current amplitude so it
        tracks growth toward equilibrium.  Returns the same dict shape as
        :meth:`SCCHModel.relax`.
        """
        F_init = self.free_energy()
        self.energy_curve = [F_init]
        F_prev = F_init
        done = 0
        converged = False
        while done < max_steps:
            this = min(chunk, max_steps - done)
            self.evolve_stabilized(dt=dt, steps=this, mobility=mobility,
                                   stab=self._stabilization())
            done += this
            if not self.check_density_health():
                break
            F_now = self.free_energy()
            rel = abs(F_now - F_prev) / max(abs(F_prev), 1e-300)
            F_prev = F_now
            if rel < tol:
                converged = True
                break
        F_final = self.free_energy()
        return dict(converged=converged, steps=done, F_init=F_init,
                    F_final=F_final,
                    rel_drop=(F_init - F_final) / max(abs(F_init), 1e-300),
                    energy_curve=list(self.energy_curve))
