# Outcome audit: lungtime-c01

Huang Z et al. Nat Med 2026;32:1233-1240 (retracted, doi:10.1038/s41591-025-04181-w)

**Level 3 - prioritise for human verification** (provisional, uncalibrated). 2 distinct items are infeasible at outcome level (T1/T1c).

Axes: reporting errors 0, outcome-incompatible items 2 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 0.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.hr_ci.lr_onesided | OS / PD-L1 / <1% | One side of the CI is closer to the HR than any likelihood-ratio interval with D=58 allows (needs >= 0.51471 each side). | -0.003886 |
| T1 | infeasible | A.hr_ci.lr_onesided | OS / Tumor burden / >=80 mm | One side of the CI is closer to the HR than any likelihood-ratio interval with D=63 allows (needs >= 0.49386 each side). | -0.004316 |
| T1 | infeasible | A.hr_ci.wald_symmetry | OS / PD-L1 / <1% | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.03848 |
| T1 | infeasible | A.hr_ci.wald_width_total | OS / Tumor burden / >=80 mm | CI too narrow for the reported events (total bound): max feasible log-width 0.97910 < required 0.98773. | -0.008633 |

## Coverage

- A.hr_ci: 89 run, 0 not applicable
- B.subgroup_underdispersion: 13 run, 0 not applicable
- info.hr_ci: 30 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- likelihood-ratio interval
