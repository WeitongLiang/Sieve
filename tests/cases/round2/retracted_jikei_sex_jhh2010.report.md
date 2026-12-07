# Outcome audit: retracted_jikei_sex_jhh2010

Yoshida H et al. J Hypertens 2010;28:1150 (retracted)

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 5 arithmetic failure(s), soft flags on 1 item(s).

Axes: reporting errors 5, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.pct | Diabetes women overall | 172/1038 = 16.570% but printed 16%. |  |
| T1 | infeasible | A.cons.pct | CHD men non-ARB | 403/1023 = 39.394% but printed 40%. |  |
| T1 | infeasible | A.cons.pct | Women aged >=55 share of women (Fig 4 N vs text '67%') | 954/1038 = 91.908% but printed 67%. |  |
| T1 | infeasible | A.t1.pct | [Men] Table 1 / CHD / CHD / Non-ARB | 403/1023 = 39.39% but printed 40%. |  |
| T1c | infeasible | A.cons.pooled_mean | FPG mg/dl women: overall vs arms | Components force overall mean in [111.5, 112.5]; printed 113. | -0.007707 |
| soft | flag | C.hr_ci.method_dependent | Primary, women >=55 | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.wald_width_arm | Primary, women >=55 | CI too narrow for the reported events (arm bound): max feasible log-width 1.02836 < required 1.03559. [Wald only; standard LR interval not excluded] | -0.007226 |
| info | flag | info.hr_ci.rounding_rescued | Angina, men | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.046 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Angina, women | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.022 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Primary, women >=55 | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.048 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 415 run, 0 not applicable
- A.hr_ci: 34 run, 0 not applicable
- A.t1: 1 run, 0 not applicable
- B.t1: 4 run, 0 not applicable
- C.hr_ci: 5 run, 0 not applicable
- info.hr_ci: 11 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- overall = disjoint union of the components, same variable
