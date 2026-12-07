# Appendix derivations and formulas: review checklist (Tier C unless noted)

Goal: does the mathematics in the methods/appendix produce the numbers in the
results? Record each finding as a `manual_review` entry with module
"derivation". Where a claim can be recomputed, write a small script and move
the finding to Tier A (e.g. a sample-size formula reproduced exactly).

1. **Sample size / power.** Recompute required events with Schoenfeld
   (`design_check.py`) or the formula the paper names. Large unexplained
   discrepancy -> flag. Exact reproduction of a printed number with a
   different formula -> note which formula.
2. **Group-sequential boundaries.** Lan-DeMets O'Brien-Fleming alpha at the
   stated information fraction: does the printed nominal alpha / CI level
   (e.g. 97.38%) correspond to the reported events? TODO script: compute the
   OBF spending boundary for a given fraction.
3. **Formulas typed in the appendix.** Check dimensions, signs, variance
   formulas (e.g. Greenwood, delta method for RMST, log-log CI). An incorrect
   formula is a finding only if the printed numbers follow it.
4. **Estimand statements.** HR described as "risk ratio", median follow-up
   by reverse KM vs among censored, ITT vs per-protocol denominators.
5. **Multiplicity.** Hierarchy/gatekeeping order respected in the claims
   (e.g. OS formally tested only after EFS significant).
6. **Model statements vs outputs.** Stratified vs unstratified HR used where
   stated; adjustment covariates; tie method; CI method.

Output for each item: `{"module": "derivation", "item": "...", "finding": "...",
"status": "flag"|"pass", "source": "Suppl p.12"}`.
