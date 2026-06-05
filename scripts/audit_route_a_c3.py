#!/usr/bin/env python3
"""Audit the impact of the C3 chemical-potential sign bug on Route A's results.

Runs Route A's OWN run_protocol on a representative (case × protocol) subset with
the original (buggy) and a sign-corrected chemical_potential — monkeypatched on
SCCHModel, everything else (frozen evolve, relax settings) left as Route A's — to
isolate the bug's effect.

Code analysis predicts: init-based metrics (ring_l1_init, roughness_init, every
*_init) are byte-identical (built before relax(), never call chemical_potential);
only relaxation-based metrics (l2_change, F_final, rel_drop, Ef_rel) move.  Route A's
PRIMARY fidelity metric and decision tree key on ring_l1_init → bug-proof.

Run:  PYTHONPATH=<RouteA>/src python3 scripts/audit_route_a_c3.py
"""
import os
import sys

import numpy as np
from scipy.fft import fft2, ifft2

ROUTEA = "/Users/bojingkai/Desktop/Route_A_protocol_robustness"
sys.path.insert(0, os.path.join(ROUTEA, "src"))

import route_a.sc_ch_model as scm                              # noqa: E402
from route_a.cases import get_case                             # noqa: E402
from route_a.pipeline import Protocol, add_relative_observables, run_protocol  # noqa: E402

_orig_cp = scm.SCCHModel.chemical_potential


def fixed_cp(self, n=None):
    """Sign-corrected δF/δn (−mu3 for the three-body term)."""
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
    mu = mu_id - mu2 - mu3
    if self.morph_constraint_weight > 0:
        mu = mu + self.morph_constraint_weight * self.constraint_mask * (n - self.n0)
    return mu


CASES = ["T0", "T2", "T4"]                       # pristine, Stone-Wales, low-angle GB
PROTOS = [Protocol("K3", "R2", "P3"),            # Route A recommended
          Protocol("K1", "R2", "P3")]            # worst kernel
NX, TOL, STEPS = 128, 1e-5, 20000


def run_all():
    rows = []
    for cname in CASES:
        case = get_case(cname)
        for p in PROTOS:
            rows.append(run_protocol(case, p, nx_long_edge=NX,
                                     relax_tol=TOL, relax_max_steps=STEPS))
    add_relative_observables(rows)
    return rows


print("running BUGGY (original SCCHModel) ...")
scm.SCCHModel.chemical_potential = _orig_cp
buggy = run_all()
print("running FIXED (corrected C3) ...")
scm.SCCHModel.chemical_potential = fixed_cp
fixed = run_all()
scm.SCCHModel.chemical_potential = _orig_cp

print("\nINIT-based metrics must be IDENTICAL (bug-proof); relaxation-based may move.")
print(f"{'case':5} {'proto':11} | {'|Δringl1_init|':>14} {'|Δrough_init|':>13} "
      f"| {'l2_change buggy→fixed':>24} {'Ef_rel buggy→fixed':>22} {'admis b/f':>10}")
max_dinit = 0.0
for rb, rf in zip(buggy, fixed):
    dl1 = abs(rb["ring_l1_init"] - rf["ring_l1_init"])
    dro = abs(rb["roughness_init"] - rf["roughness_init"])
    max_dinit = max(max_dinit, dl1, dro)
    print(f"{rb['case']:5} {rb['protocol']:11} | {dl1:>14.2e} {dro:>13.2e} | "
          f"{rb['l2_change']:>10.4f}→{rf['l2_change']:<11.4f} "
          f"{rb['Ef_rel']:>9.4f}→{rf['Ef_rel']:<10.4f} "
          f"{str(rb['admissible'])[0]}/{str(rf['admissible'])[0]}")

print(f"\nworst |Δ(init-based metric)| = {max_dinit:.2e}  "
      f"({'IDENTICAL — init metrics bug-proof' if max_dinit < 1e-9 else 'UNEXPECTED'})")
# relative shift of the affected metrics
def relshift(key):
    ds = [abs(rb[key] - rf[key]) / max(abs(rb[key]), 1e-12)
          for rb, rf in zip(buggy, fixed)
          if np.isfinite(rb[key]) and np.isfinite(rf[key])]
    return (np.median(ds), np.max(ds)) if ds else (float("nan"), float("nan"))
for key in ("l2_change", "Ef_rel", "F_final"):
    med, mx = relshift(key)
    print(f"  {key:10}: median |Δ|/|val| = {med:.2%}, max = {mx:.2%}")
# does the recommended protocol still win on ring_l1_init? (bug-proof, but show it)
print("\nring_l1_init (lower=better) by protocol, per case (FIXED == BUGGY):")
for rf in fixed:
    print(f"  {rf['case']:5} {rf['protocol']:11} ring_l1_init={rf['ring_l1_init']:.4f}")
