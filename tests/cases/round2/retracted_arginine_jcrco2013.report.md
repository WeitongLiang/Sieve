# Outcome audit: retracted_arginine_jcrco2013

Zhao H et al. J Cancer Res Clin Oncol 2013;139:1465 (retracted)

**Level 3 - prioritise for human verification** (provisional, uncalibrated). 1 T1 item plus soft / inferred-premise signals on >=2 other items.

Axes: reporting errors 1, outcome-incompatible items 1 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 3.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.test_p | Table 1 operation | Printed p 0.95 not attainable from the printed data: {'Pearson': [0.33088, 0.33088], 'Yates': [0.50516, 0.50516], 'Fisher exact': [0.37389, 0.37389]}. |  |
| T1 | infeasible | A.hr_ci.wald_width_arm | OS arginine vs control (deaths as printed: 17/37 vs 6/36) | CI too narrow for the reported events (arm bound): max feasible log-width 1.15357 < required 1.86141. | -0.7078 |
| T1 | infeasible | A.hr_ci.wald_width_total | OS arginine vs control (deaths as printed: 17/37 vs 6/36) | CI too narrow for the reported events (total bound): max feasible log-width 1.15357 < required 1.63472. | -0.4812 |
| soft | flag | C.hr_ci.p_floor | OS arginine vs control (deaths as printed: 17/37 vs 6/36) | With D1=17, D0=6 and HR 0.53, a Wald p cannot be below 0.175 (LR/score: 0.122); printed 0.03. [test not known to be Wald] | -0.6985 |
| soft | flag | C.hr_ci.wald_symmetry | Gender (Table 4) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.1404 |
| soft | flag | C.hr_ci.wald_symmetry | Age (Table 4) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.02485 |

## Coverage

- A.cons: 18 run, 0 not applicable
- A.hr_ci: 5 run, 4 not applicable
- B.t1: 2 run, 0 not applicable
- C.hr_ci: 8 run, 0 not applicable
- info.hr_ci: 3 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- Wald-type test from an unweighted Cox fit, model-based variance
- PREMISE INFERRED: test taken as Wald or LR (not a score/log-rank test), which the paper does not state
