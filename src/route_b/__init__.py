"""Route B — XPFC parameter → mechanical-property global sensitivity matrix.

Fixes Route A's recommended MD→ψ protocol (K3/R2/P3) and performs a variance-based
(Sobol) global sensitivity analysis of the model parameters {r₀, R, α, ψ̄} + X
(path B; see ../../DECISIONS.md L9) against a battery of DIMENSIONLESS mechanical /
defect / grain-boundary responses.

The model is a mesoscale SC-CH testbed (see docs/DESIGN_DOSSIER.md §3): all
quantities are dimensionless and we report relative sensitivities, never absolute
energetics.
"""
