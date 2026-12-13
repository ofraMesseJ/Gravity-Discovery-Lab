---
name: equivalence-kill
description: Runs symbolic frame-collapse checks, stability audits, graph-null comparisons, and INSPIRE-HEP literature deduplication against generated gravity candidates. Use after novelty-hunt or whenever validating a new candidate theory.
---
# Equivalence Kill Workflow
1. Run the automated killer script:
   `python verifiers/equivalence_killer.py --in experiments/candidates.json --out experiments/survivors.json --dead-ends DEAD_ENDS.md`
2. Inspect `experiments/survivors.json`.
3. For every survivor:
   - Check `inspire_check.total_hits`. If `total_hits` is high, inspect `top_matches` and determine whether the exact coupling or kernel is genuinely distinct from the cited papers.
   - If the survivor duplicates a listed paper, append it manually to `DEAD_ENDS.md` with the matching arXiv ID and remove it from `experiments/survivors.json`.
4. Append verified novel survivors to `SURVIVORS.md` with their ID, exact mathematical expression or genome, and survival score.
