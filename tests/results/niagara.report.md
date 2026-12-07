# Outcome audit: niagara

Powles T et al. N Engl J Med 2024;391:1773-86 (NIAGARA)

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 1 arithmetic failure(s), soft flags on 4 item(s).

Axes: reporting errors 1, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 0.8828387315554742, soft-flag items 4.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.pct | OS deaths durvalumab (Fig 3A) | 136/553 = 24.593% but printed 25.5%. |  |
| soft | flag | C.cons.partition_nonexhaustive | OS / Race | Subgroup events sum to 298 < overall 305 (partition declared non-exhaustive). |  |
| soft | flag | C.cons.partition_nonexhaustive | OS / Race | Subgroup n sum to 1027 < overall 1063 (partition declared non-exhaustive). |  |
| soft | flag | C.hr_ci.method_dependent | OS / Sex / Female | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.method_dependent | OS / Region / North America and Australia | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.method_dependent | OS / Histology / Divergent/subtypes | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.wald_symmetry | OS / Sex / Female | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [Wald only; standard LR interval not excluded] | -0.001463 |
| soft | flag | C.hr_ci.wald_symmetry | OS / Region / North America and Australia | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [Wald only; standard LR interval not excluded] | -0.01888 |
| soft | flag | C.hr_ci.wald_width_arm | OS / Histology / Divergent/subtypes | CI too narrow for the reported events (arm bound): max feasible log-width 1.08907 < required 1.09669. [Wald only; standard LR interval not excluded] | -0.007614 |
| info | flag | info.hr_ci.rounding_rescued | OS / Age / >=65 yr | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.008 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | OS / Sex / Male | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.010 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | OS / Previous BCG / No | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.016 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | OS / Tumor stage / >T2N0 | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.002 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | OS / CrCl / >=60 | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.001 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 29 run, 0 not applicable
- A.hr_ci: 83 run, 2 not applicable
- A.km: 12 run, 0 not applicable
- A.rt_info: 0 run, 1 not applicable
- B.subgroup_underdispersion: 8 run, 2 not applicable
- B.t1: 2 run, 0 not applicable
- C.cons: 2 run, 0 not applicable
- C.design: 2 run, 0 not applicable
- C.hr_ci: 8 run, 0 not applicable
- info.hr_ci: 27 run, 0 not applicable
- info.km: 6 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
