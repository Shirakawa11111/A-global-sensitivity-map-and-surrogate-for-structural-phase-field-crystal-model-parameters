# A global sensitivity map and surrogate for structural phase-field-crystal model parameters

Reproducibility repository for the manuscript

> **Which knob controls which property? A global sensitivity map and surrogate for
> structural phase-field-crystal model parameters**
> J. Bo, X.-W. Lei, T. Lu, T. Fujii (Institute of Science Tokyo). Target: *npj Computational Materials*.

This is **Route B** of a staged phase-field-crystal program (A→B→C). It treats the peaked-kernel
structural-PFC (XPFC) free energy as a *dimensionless* map from four parameters
— correlation length `r0`, kernel peak height `R`, peak width `alpha`, mean density `psi_bar` —
to nine perfect-crystal mechanical responses plus the grain-boundary energy, and quantifies
**which parameter controls which property** via global variance-based (Sobol) sensitivity analysis,
a per-response GP/RandomForest ensemble surrogate, an analytic polynomial-chaos (PCE) cross-check,
inverse calibration, and an explicit reliable-domain characterization.

All quantities are **dimensionless**.

## Key results
- **Different responses → different controlling parameters:** lattice constant ← `r0`;
  stiffnesses/energy scales ← `R`; Poisson ratio and `C12` ← `alpha`; grain-boundary energy
  ← `R`+`alpha` (strong interaction); mean density uniformly weak.
- **Converged** at Saltelli base `N=256` (dominant parameter unchanged for all 9/9 responses vs `N=128`).
- **Ensemble surrogate:** GP wins on the 7 smooth responses (CV R² 0.80–0.97), RF on the 2
  noise-limited ones (`a*`, `K`); analytic-PCE Sobol indices are mutually consistent with Saltelli
  (correlation 0.98).
- **Reliable domain (honest):** the affine elastic tensor is a stiff upper bound (a direct relaxed
  shear modulus is 0.52×); the grain-boundary energy is robustly defined only near Σ19 (≈13°), and
  low-angle Read–Shockley behaviour is inaccessible at any feasible box size.

## Repository layout
```
src/route_b/        model + analysis package (dimensionless XPFC, elastic, CSL gamma_GB, Sobol, surrogate)
  model.py            peaked-kernel SC-CH/XPFC model (+ corrected C3 chemical potential, sheared metric)
  elastic.py          zero-stress lattice, affine elastic tensor, relaxed shear modulus
  bicrystal_csl.py    CSL commensurate symmetric-tilt bicrystal construction
  gb.py               grain-boundary energy (self-referenced local-energy excess, two estimators)
  sobol.py            Saltelli sampling + Sobol analysis (SALib) over the 4 parameters
  surrogate.py        EnsembleSurrogate (noise-floored GP / RF) + analytic-PCE Sobol + calibration
  feasibility.py, seed.py, observables.py, config_b.py
scripts/            runnable entry points (see "Reproducing the figures")
outputs/            released results: Sobol indices (JSON), Saltelli samples (CSV), all figures
paper/              manuscript (main.tex, refs.bib, figures/, abstract_zh.md) -> main.pdf
docs/               RESULTS.md, NOVELTY.md, DESIGN_DOSSIER.md, DECISIONS.md, INTERNAL_REVIEW_B.md
```

## Install
```bash
python3 -m venv env && source env/bin/activate
pip install -r requirements.txt        # numpy 1.26, scipy, scikit-learn, SALib 1.4.8, matplotlib, joblib
```

## Reproducing the figures
Run from the repository root with `PYTHONPATH=src`. The large Sobol sweeps are parallel
(`--njobs`) and were run on an HPC cluster; the surrogate/figure steps run locally.

| Paper figure | Command | Output |
|---|---|---|
| Fig.1 feasible region | `python3 scripts/run_feasibility.py` | `outputs/fig1_phase_diagram_full.png` |
| Fig.2 sensitivity matrix | `python3 scripts/run_sobol.py --full --N 256 --njobs <P>` then `python3 scripts/make_fig4.py` | `outputs/fig4_full_sensitivity_matrix.png` |
| Fig.3 surrogate + PCE-Saltelli | `python3 scripts/run_surrogate.py` | `outputs/fig5_surrogate_comparison.png` |
| Fig.4 shear C66 (affine vs relaxed) | `python3 scripts/run_shear_c66.py` | `outputs/fig6_shear_c66.png` |
| Fig.5 grain-boundary reliable window | `python3 scripts/run_read_shockley.py --njobs <P>` then `python3 scripts/make_fig7_gb_window.py` | `outputs/fig7_gb_reliable_window.png` |
| gamma_GB sensitivity (Sigma19) | `python3 scripts/run_gb_sobol.py` | `outputs/gb_sobol_indices.json` |

(The paper figure numbers differ from the historical output filenames; the table maps them.)

## Notes
- A sign error in the three-body (C3) chemical-potential term of the vendored solver was corrected
  (`src/route_b/model.py`); the corrected term is used in all reported results (<=0.2% effect, audited
  in `docs/ROUTE_A_C3_AUDIT.md`).
- The grain-boundary energy uses a self-referenced local-energy excess with two independent
  bulk-reference estimators; it is treated as reliable only where they agree (near Sigma19).

## Citation
If you use this code, please cite the manuscript above (citation block to be updated on publication).

## License
Released under the MIT License (see `LICENSE`).
