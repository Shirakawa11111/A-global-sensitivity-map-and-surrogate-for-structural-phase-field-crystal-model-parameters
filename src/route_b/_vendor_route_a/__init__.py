"""Vendored, FROZEN copies of Route A core modules (the validated anchor).

Copied verbatim from Route_A_protocol_robustness/src/route_a/ on 2026-06-02:
  - sc_ch_model.py  (SCCHModel — conserved Cahn–Hilliard / XPFC continuum model)
  - config.py       (REFERENCE_XPFC_PARAMS, evolution params, field targets)

Do NOT edit these. Route B extends SCCHModel via ``route_b.model.PeakedXPFCModel``;
the Bessel kernel here must stay byte-faithful so ``kernel_form='bessel'``
reproduces the Paper-1/Route-A anchor exactly (regression-tested).
"""
