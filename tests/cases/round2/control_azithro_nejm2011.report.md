# Outcome audit: control_azithro_nejm2011

Albert RK et al. Azithromycin for prevention of COPD exacerbations. NEJM 2011;365:689

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 0 arithmetic failure(s), soft flags on 1 item(s).

Axes: reporting errors 0, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) None, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| soft | flag | C.hr_ci.wald_symmetry | First intubation | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -1.027 |

## Coverage

- A.hr_ci: 5 run, 6 not applicable
- C.hr_ci: 7 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
