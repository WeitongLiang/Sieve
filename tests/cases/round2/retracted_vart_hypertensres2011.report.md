# Outcome audit: retracted_vart_hypertensres2011

Narumi H et al. VART. Hypertens Res 2011;34:62 (retracted)

**Level 3 - prioritise for human verification** (provisional, uncalibrated). 1 T1 item plus soft / inferred-premise signals on >=2 other items; also 3 item(s) infeasible under an inferred premise.

Axes: reporting errors 5, outcome-incompatible items 1 (plus 3 under an inferred premise), rarity p (Bonferroni) 0.7934260339548553, soft-flag items 2.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.pct | Transition to dialysis valsartan | 0/510 = 0.000% but printed 0.4%. |  |
| T1 | infeasible | A.cons.ratio | New-onset diabetes OR | est printed 0.47 vs 0.4828; hi printed 1.11 vs 1.1393 |  |
| T1 | infeasible | A.cons.test_p | AE Headache | Printed p 0.05 not attainable from the printed data: {'Pearson': [0.04487, 0.04487], 'Yates': [0.13235, 0.13235], 'Fisher exact': [0.06189, 0.06189]}. |  |
| T1 | infeasible | A.cons.test_p | AE Palpitations | Printed p 0.16 not attainable from the printed data: {'Pearson': [0.3166, 0.3166], 'Yates': [0.99922, 0.99922], 'Fisher exact': [0.49951, 0.49951]}. |  |
| T1 | infeasible | A.cons.test_p | AE Rash | Printed p 0.05 not attainable from the printed data: {'Pearson': [0.04487, 0.04487], 'Yates': [0.13235, 0.13235], 'Fisher exact': [0.06189, 0.06189]}. |  |
| T1 | infeasible | A.hr_ci.lr_onesided | Angina (Table 5) | One side of the CI is closer to the HR than any likelihood-ratio interval with D=4 allows (needs >= 1.95996 each side). | -2.196 |
| T1 | infeasible | A.hr_ci.wald_symmetry | Angina (Table 5) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -1.041 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Primary (Fig 3) | With D1=21, D0=21 and HR 1.0, a Wald p cannot be below 0.868 (LR/score: 0.868); printed 0.843. | -0.01243 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Primary (Table 5) | With D1=21, D0=21 and HR 1.0, a Wald p cannot be below 0.868 (LR/score: 0.868); printed 0.8432. | -0.01256 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Stroke (Table 5) | With D1=10, D0=10 and HR 1.0, a Wald p cannot be below 0.909 (LR/score: 0.909); printed 0.8445. | -0.03179 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Angina (Table 5) | With D1=2, D0=2 and HR 1.0, a Wald p cannot be below 0.959 (LR/score: 0.959); printed 0.9313. | -0.01275 |
| soft | flag | C.hr_ci.method_dependent | Primary (Fig 3) | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.wald_symmetry | Primary (Fig 3) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [Wald only; standard LR interval not excluded] | -0.003491 |
| soft | flag | C.km.person_time_tight | Primary composite / Amlodipine | Printed 1648 PY >= risk-table floor 1639.0; slack 9.5 PY for 173 patients leaving the table (mid-interval leaving would add 86.5) plus 338 still at risk at t=48. Requires almost all leaving at interval starts and almost no follow-up beyond the last time. | -12.12 |
| info | flag | info.cons.partition_nonexhaustive | AE total (patients) vs listed AE rows, valsartan | Subgroup n sum to 23 < overall 25 (partition declared non-exhaustive). |  |
| info | flag | info.hr_ci.rounding_rescued | Primary (Table 5) | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.010 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | AMI (Table 5) | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.043 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Dialysis or creatinine doubling (Table 5) | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.056 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 75 run, 0 not applicable
- A.hr_ci: 40 run, 0 not applicable
- A.km: 5 run, 0 not applicable
- B.t1: 2 run, 0 not applicable
- C.hr_ci: 11 run, 0 not applicable
- C.km: 1 run, 0 not applicable
- info.cons: 1 run, 0 not applicable
- info.hr_ci: 12 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- Wald-type test from an unweighted Cox fit, model-based variance
- PREMISE INFERRED: test taken as Wald or LR (not a score/log-rank test), which the paper does not state
- likelihood-ratio interval
