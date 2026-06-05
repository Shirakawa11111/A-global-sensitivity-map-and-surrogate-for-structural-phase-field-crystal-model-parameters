# Internal Pre-Submission Review — Route B manuscript
**Target:** npj Computational Materials · **Mode:** full (5 reviewers) · **Date:** 2026-06-06
**Manuscript:** `paper/main.tex` (11-pp draft) · *Read-only review — manuscript not modified.*

> Simulated adversarial pre-submission review. Scores use the 5-dimension rubric
> (Originality 20 / Rigor 25 / Evidence 25 / Coherence 15 / Writing 15).

---

## Phase 0 — Reviewer configuration
| # | Persona | Lens |
|---|---|---|
| EIC | npj Comput. Mater. editor, multiscale/phase-field | journal fit, significance, "so what" |
| R1 | UQ + surrogate-stats methodologist | Saltelli/Sobol rigor, CV, PCE, calibration |
| R2 | PFC/XPFC theorist | physics correctness, parameter choices, GB measurement |
| R3 | Materials-informatics / ICME | reusability, generalizability, who uses this |
| R4 | Devil's Advocate | strongest counter-arguments, circularity, scope |

---

## EIC review
**Summary.** Reframes XPFC parameterization as an inverse problem and delivers a global Sobol map + surrogate + honest reliable-domain. The framing is genuinely useful and the honesty is refreshing. **Significance is the swing factor for npj.**

**Strengths.** (1) Clear, novel framing ("which knob controls which property"). (2) Convergence (9/9 rankings) + dual-method (PCE↔Saltelli) checks signal care. (3) The reliable-domain map (esp. the negative low-angle γ_GB result) is unusually honest and is itself a contribution.

**Concerns.**
- **E1 (significance, MAJOR).** A skeptical editor will ask whether applying standard Sobol+GP to a 4-parameter model clears npj's bar, or reads as a routine application. The manuscript must argue significance harder up front — lead with the *reusable artifact* + *reliable-domain methodology* as the contribution, not the indices themselves. Add one concrete "a practitioner who wants property X turns knob Y" worked example.
- **E2 (audience contact, MAJOR).** Fully dimensionless with no bridge to any material makes the "who benefits" question sharp. At minimum, state the intended workflow (this map → Route C absolute calibration) concretely in the Introduction, not just the Discussion.

**Scores:** Orig 78 · Rigor 76 · Evidence 72 · Coherence 84 · Writing 82. **Recommendation: Major Revision.**

---

## R1 — Methodology (UQ + surrogate stats)
**M1 (γ_GB sampling, MAJOR).** The perfect-crystal matrix is converged at N=256, but the γ_GB row rests on **N=64 at a single misorientation (Σ19)**. Two gaps: (i) no convergence evidence for the γ_GB indices themselves (show N=32→64, or CIs); (ii) the indices are conditioned on one angle — state this in the Results caption, not only in §2.4.
**M2 (affine-tensor sensitivity validity, MAJOR).** Sensitivities are computed on the *affine* tensor, whose absolute ν≈0 is unphysical (a triangular lattice relaxes to ν≈1/3). The claim that "relaxation rescales uniformly" (so rankings survive) is asserted, not shown — and the 19% affine shear vs. isotropy mode-dependence directly contradicts "uniform." Provide at least a reference-point relaxed tensor and argue ranking invariance, or soften to "rankings of affine responses."
**M3 (GP noise floor, MODERATE).** Raising the WhiteKernel lower bound to 1e-2 "to prevent overfit" is a tunable that can deflate CV R² and bias the GP-vs-RF selection. Report sensitivity to the floor, or justify the value. K_relaxed GP R²=0.53 even after the raise is a red flag worth a sentence.
**M4 (calibration weakness, MODERATE).** ν inverse-calibration error 13.8% is weak and under-explained; either show the GP-only calibration (your own note says it gives 5.7%) or frame the ensemble's role honestly.
**M5 (reproducibility, MODERATE).** "Released in the project repository" needs a real URL/DOI and a statement that the corrected three-body (C3) chemical-potential term was used throughout (the vendored-solver bug fix), with the ≤0.2% audit cited.

**Scores:** Orig 75 · Rigor 70 · Evidence 70 · Coherence 82 · Writing 84. **Major Revision.**

---

## R2 — Domain (PFC/XPFC theory)
**D1 (X fixed, MAJOR).** The three-body strength X is held at 2.5, yet X strongly shapes structure selection and elasticity in structural PFC. A four-parameter map that silently fixes a known-influential fifth parameter risks bias. Justify (e.g., X is set by target symmetry) and flag prominently; ideally show one X-perturbation check.
**D2 (γ_GB physics, MAJOR — overlaps M1 from a physics angle).** Reporting GB-energy sensitivity from a single CSL angle, in a model that premelts at high angle and is unmeasurable at low angle, is a thin basis for "the grain-boundary energy is controlled by R+α." Reframe as "near-Σ19 boundary energy" and discuss whether the R+α dominance is expected to hold across the (inaccessible) angle range.
**D3 (kernel/anchor, MINOR).** The peaked-kernel ↔ Bessel-anchor curvature match (x*≈5.136) and why the Gaussian peak is the right path-B form deserve one more sentence + a citation to the structural-PFC kernel literature (greenwood2011 is cited; tie it in at the kernel definition).
**D4 (reference values, MINOR).** State the reference R, α in the main text where the kernel is introduced (currently only ranges), so readers can place the sweep.

**Scores:** Orig 80 · Rigor 74 · Evidence 72 · Coherence 83 · Writing 83. **Major Revision.**

---

## R3 — Perspective (materials informatics / ICME)
**P1 (generalizability, MODERATE).** The pipeline (feasible region → Sobol → ensemble surrogate → PCE cross-check → calibration → reliable domain) is the transferable contribution and should be sold as a *template* applicable to other PFC/DFT-parameterized models. State this explicitly; it broadens impact beyond one kernel.
**P2 (surrogate value-add, MODERATE).** With only 4 inputs, a reader may ask why a surrogate is needed at all (the full model is cheap-ish). Clarify the surrogate's purpose: enabling fast inverse calibration and the PCE-analytic-Sobol unification, not forward speedup.
**P3 (artifact packaging, MINOR).** For an informatics audience, a one-line "what you get" (functions, inputs, outputs) and an example call would substantially raise the reuse value.

**Scores:** Orig 82 · Rigor 78 · Evidence 74 · Coherence 85 · Writing 84. **Minor–Major Revision.**

---

## R4 — Devil's Advocate
**Strongest counter-argument.** *"The headline 'different responses → different controlling parameters' is largely preordained by the kernel's construction: r₀ sets the wavelength (so of course it sets the lattice constant), and R is the peak amplitude (so of course it sets stiffness). The Sobol machinery may be confirming definitions rather than discovering structure. The genuinely non-obvious claims — the R–α interaction for γ_GB, and the α→Poisson split — rest on the two least reliable parts of the study (a single GB angle; the affine ν whose absolute value is wrong)."*

**CRITICAL / MAJOR issues.**
- **DA1 (MAJOR, partial circularity).** Address the "Sobol confirms definitions" critique head-on: emphasize the *non-trivial* findings (R–α interaction; the α vs R split between ν and stiffness; ψ̄'s uniform weakness; the noise-limited a*/K), which are not deducible by inspection.
- **DA2 (MAJOR).** PCE↔Saltelli corr 0.981 is presented as independent validation but both are variance decompositions of the same responses on overlapping designs — agreement is partly expected. Temper "two independent methods agree" to "two estimators are mutually consistent," and note the shared-sample caveat.
- **DA3 (MODERATE).** The abstract's "0.52× smaller" relaxed shear is a strong admission that absolute elastic outputs are off by ~2×; ensure the abstract/intro never imply absolute predictive value.
- **DA4 (MODERATE).** "First global Sobol SA of PFC" — soften to "to our knowledge" (already done) and pre-empt a missed-prior-work desk reject by citing the closest adjacent SA-in-materials work explicitly (montesdeoca2021 is in; add one crystal-plasticity calibration cite if available).

**"So what?" test:** Passes *if* reframed around the reusable methodology + reliable-domain mapping + the non-obvious findings; fails if sold as "we computed Sobol indices."

---

## Phase 2 — Editorial synthesis & decision

**Consensus (≥3 reviewers):**
1. **Significance must be reframed** around the reusable artifact + reliable-domain methodology + non-obvious findings (EIC E1, R3 P1/P2, DA1). 
2. **γ_GB single-angle / N=64** needs convergence evidence + explicit scoping (M1, D2).
3. **Affine-tensor sensitivity validity** must be defended (relaxed reference + ranking-invariance argument) or claims softened (M2, DA3).
4. **X-fixed** must be justified/flagged (D1).
5. **Reproducibility** (repo URL/DOI + C3-fix statement) (M5).

**Disagreement:** R3 leans Minor; others Major. Arbitration: the affine-validity (M2) and single-angle γ_GB (M1/D2) issues are substantive enough that **Major Revision** is the correct decision. No CRITICAL (accept-blocking) issue was found by the Devil's Advocate — the science is sound; the issues are framing, scoping, and defending.

### DECISION: **Major Revision** (no fatal flaw; all issues addressable without new large-scale compute except possibly a γ_GB convergence run)

### Prioritized Revision Roadmap
| P | Item | Effort | Source |
|---|---|---|---|
| **1** | Reframe Intro+Abstract significance: lead with reusable pipeline + reliable-domain + non-obvious findings; add a concrete "knob→property" usage line | Low (writing) | E1, P1, DA1 |
| **2** | γ_GB: add N-convergence evidence (or CIs) + label the matrix row/caption "near Σ19"; scope the R+α claim | Med (small N=32 run + text) | M1, D2 |
| **3** | Affine tensor: add reference-point relaxed tensor (have shear; add relaxed biaxial) + argue ranking invariance; soften "uniform rescaling" | Med | M2, DA3 |
| **4** | Justify/flag X fixed (symmetry rationale); note as limitation | Low | D1 |
| **5** | Temper PCE↔Saltelli to "mutually consistent" + shared-sample caveat | Low | DA2 |
| **6** | Reproducibility: repo URL/DOI + C3-fix-used statement + ≤0.2% audit cite | Low | M5 |
| **7** | GP noise-floor justification + GP-only calibration number for ν | Low | M3, M4 |
| **8** | State reference R, α at kernel intro; tie kernel form to greenwood2011 | Low | D3, D4 |

**Mean score:** ~78 (Orig) / 74 (Rigor) / 72 (Evidence) / 83 (Coherence) / 83 (Writing). Above-threshold for npj *conditional on* a convincing significance reframe and the γ_GB/affine defenses.

---

## Revision applied (2026-06-06) — response to roadmap
| P | Item | Status | What changed in `main.tex` |
|---|---|---|---|
| 1 | Significance reframe | ✅ done | New Intro paragraph: threefold contribution (recipe / non-obvious findings / reusable pipeline + reliable-domain as deliverable); concrete knob→property recipe |
| 2 | γ_GB single-angle / N=64 | ✅ text + CIs | §2.4 now reports bootstrap CIs ($S_T^R{=}0.88{\pm}0.46$, $S_T^\alpha{=}0.82{\pm}0.33$), states $R{+}\alpha$ robust (lower bounds ≫ $r_0,\bar\psi$), scopes to Σ19 + flags $N{=}64$; Fig.2 caption labels the GB row $N{=}64$/Σ19. *Full N-convergence re-run deferred (estimator changed since the N=64 production run; CIs used instead).* |
| 3 | Affine-tensor validity | ✅ softened + relaxed ref | §2.4 drops "rescales uniformly" → "smooth monotonic rescaling expected to preserve rankings"; cites relaxed $K$ and relaxed $C_{66}{=}133$; full relaxed sweep deferred to Route C |
| 4 | X fixed | ✅ done | §2.1 justifies (X selects/stabilises triangular symmetry; isolates the 4 tuned knobs) + flags opening X as future work |
| 5 | PCE↔Saltelli temper | ✅ done | §2.3 + abstract → "mutually consistent" with shared-design caveat |
| 6 | Reproducibility | ✅ done | Data-availability: repo URL + Zenodo-on-acceptance + "corrected C3 term used in all results"; Methods C3 "used throughout" |
| 7 | GP floor + GP-only ν | ✅ done | §2.3: GP-only calibration ν error $5.7\%$ stated; noise-floor rationale added |
| 8 | Reference R,α + kernel cite | ✅ done | §2.1 cites greenwood2011 at kernel; reference $(R,\alpha){=}(1.92,0.816)$ already in text |
| DA1 | Non-obvious findings | ✅ done | Intro + (implicit) Discussion emphasise width/height split, R–α interaction, ψ̄ irrelevance, noise-limited a*/K |

**Outcome:** 8/8 roadmap items + DA1/DA2 addressed in text. Two items carry honest deferrals (full γ_GB N-convergence; full relaxed sensitivity sweep → Route C), both stated explicitly in the manuscript. Revised draft compiles to a 12-page PDF, 16 refs, no undefined citations. **Residual reviewer risk is now significance-judgment (subjective) rather than a methodological gap.**
