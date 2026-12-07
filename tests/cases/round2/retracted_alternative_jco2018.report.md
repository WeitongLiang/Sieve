# Outcome audit: retracted_alternative_jco2018

Johnston SRD et al. ALTERNATIVE. JCO 2018;36:741 (retracted 2020)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). 1 item is infeasible at outcome level (T1/T1c).

Axes: reporting errors 0, outcome-incompatible items 1 (plus 0 under an inferred premise), rarity p (Bonferroni) None, soft-flag items 0.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.hr_ci.wald_width_arm | OS LAP+TRAS+AI vs TRAS+AI | CI too narrow for the reported events (arm bound): max feasible log-width 1.10823 < required 1.11530. | -0.007075 |
| info | flag | info.hr_ci.rounding_rescued | PFS LAP+TRAS+AI vs TRAS+AI | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.006 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | PFS sens: non-radiologic PD | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.001 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 26 run, 0 not applicable
- A.hr_ci: 29 run, 5 not applicable
- A.km: 8 run, 0 not applicable
- C.hr_ci: 4 run, 0 not applicable
- info.hr_ci: 8 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
