# Gravity Discovery Lab — Research Invariants

## Core Mandate
- Assume every newly generated gravity model is FALSE or a disguised known theory until it passes `verifiers/equivalence_killer.py` AND numerical stability checks.
- Never invent analytic results by hand when a script can verify them. Execute Python via the workspace terminal and inspect exit codes and JSON artifacts.

## Non-Negotiable Physics Gates
1. **Causality & Stability:** Memory kernels must have zero poles in the right half-plane (Re(s) greater than 0) and preserve attractive gravity at IR scales (s -> 0).
2. **Non-Triviality:** Metric-Affine Lagrangians must survive projective shifts, Weyl rescalings, and algebraic elimination of auxiliary fields without collapsing to General Relativity (GR) + minimal matter.
3. **Emergent Geometry:** Discrete spacetime rules must avoid trivial collapse (disconnected, complete, or scale-free preferential attachment) and demonstrate stable spectral dimension and defect-defect geodesic convergence.
4. **Literature Novelty:** Any surviving candidate must be queried against the INSPIRE-HEP REST API before being written to `SURVIVORS.md`.

## Iteration Protocol
- Run `python generators/frontier_generator.py --frontier all --count 15 --out experiments/candidates.json`
- Run `python verifiers/equivalence_killer.py --in experiments/candidates.json --out experiments/survivors.json --dead-ends DEAD_ENDS.md`
- Never re-test a mathematical signature hash already recorded in `DEAD_ENDS.md`.
- Only escalate candidates in `experiments/survivors.json` to full perturbation analysis or GWOSC data matching.
