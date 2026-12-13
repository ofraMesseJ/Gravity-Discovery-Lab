---
name: novelty-hunt
description: Generates novel candidate theories across memory gravity, metric-affine hybrids, and emergent discrete spacetime. Use when launching a new discovery sweep or expanding the candidate pool.
---
# Novelty Hunt Workflow
1. Check `DEAD_ENDS.md` to confirm previous seeds and killed regions.
2. Choose a fresh integer seed and execute:
   `python generators/frontier_generator.py --frontier all --count 25 --seed <NEW_SEED> --out experiments/candidates.json`
3. Verify `experiments/candidates.json` is valid JSON and confirm candidates span all three frontiers.
4. Immediately hand off to the `equivalence-kill` skill before performing any manual interpretation.
