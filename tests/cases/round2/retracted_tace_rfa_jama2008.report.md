# Outcome audit: retracted_tace_rfa_jama2008

Cheng BQ et al. JAMA 2008;299:1669 (retracted 2009)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). Tier-B Bonferroni p = 2.7e-06.

Axes: reporting errors 7, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 2.722996295112523e-06, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.partition | Performance status RFA | Subgroup n sum to 108, overall is 100. | -8 |
| T1 | infeasible | A.cons.partition | Size 3.1-5 TACE: Table 1 size range vs uni+multinodular 3.1-5 | Subgroup n sum to 45, overall is 46. | -1 |
| T1 | infeasible | A.cons.partition | Size >5 TACE: Table 1 size range 5.1-7 + >7 vs uni+multinodular >5 | Subgroup n sum to 50, overall is 49. | -1 |
| T1 | infeasible | A.cons.partition | Size 3.1-5 RFA: Table 1 size range vs uni+multinodular 3.1-5 | Subgroup n sum to 47, overall is 48. | -1 |
| T1 | infeasible | A.cons.partition | Size >5 RFA: Table 1 size range 5.1-7 + >7 vs uni+multinodular >5 | Subgroup n sum to 53, overall is 52. | -1 |
| T1 | infeasible | A.cons.partition | Size 3.1-5 TACE-RFA: Table 1 size range vs uni+multinodular 3.1-5 | Subgroup n sum to 45, overall is 46. | -1 |
| T1 | infeasible | A.cons.partition | Size >5 TACE-RFA: Table 1 size range 5.1-7 + >7 vs uni+multinodular >5 | Subgroup n sum to 51, overall is 50. | -1 |
| T3 | implausible | B.t1.carlisle | Table 1 | Stouffer over 11 variables: p(too similar)=6.81e-07, p(too different)=1 | p=1.36e-06 |
| soft | flag | C.km.no_early_censoring | OS multinodular / TACE | Summaries force zero censoring by t=12; plausible only with complete early follow-up (cf. LungTIME retraction notice). |  |
| info | flag | info.cons.partition_nonexhaustive | Performance status TACE | Subgroup n sum to 86 < overall 95 (partition declared non-exhaustive). |  |

## Coverage

- A.cons: 152 run, 0 not applicable
- A.hr_ci: 17 run, 7 not applicable
- A.km: 63 run, 0 not applicable
- B.t1: 2 run, 0 not applicable
- C.hr_ci: 6 run, 0 not applicable
- C.km: 1 run, 0 not applicable
- info.cons: 1 run, 0 not applicable
- info.hr_ci: 2 run, 0 not applicable
- info.km: 8 run, 0 not applicable

## Assumptions and premises behind the findings

- simple randomisation; stratification variables excluded
- independent variables (correlation inflates both tails)
- max-p over rounding cells (each tail uses its least favourable per-variable p)
