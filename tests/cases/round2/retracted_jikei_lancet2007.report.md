# Outcome audit: retracted_jikei_lancet2007

Mochizuki S et al. Jikei Heart Study. Lancet 2007;369:1431 (retracted 2013)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). 1 item is infeasible at outcome level (T1/T1c).

Axes: reporting errors 5, outcome-incompatible items 1 (plus 0 under an inferred premise), rarity p (Bonferroni) 0.023129152423945643, soft-flag items 0.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.cross_ref | Dissecting aneurysm HR (CI, p) | Same quantity printed differently: {'Text p1436': '0.19 (0.04-0.94), p=0.0293', 'Fig 3': '0.19 (0.04-0.88), p=0.0340'} |  |
| T1 | infeasible | A.cons.partition | Person-years | Subgroup n sum to 8647, overall is 8627. | -20 |
| T1 | infeasible | A.cons.rate | Death non-ARB per 1000 PY | 27/4321 x 1000 = 6.249, printed 6.3. |  |
| T1c | infeasible | A.cons.subset_mean | FPG valsartan: Table 1 (n=1541) vs Table 4 baseline (n=1488) | Subset of 1488 with mean 7.0 inside 1541 with mean 6.5 forces the other 53 to average between -10.40 and -4.68, outside the possible range [0.0, None]. |  |
| T1c | infeasible | A.cons.subset_mean | FPG non-ARB: Table 1 (n=1540) vs Table 4 baseline (n=1489) | Subset of 1489 with mean 7.0 inside 1540 with mean 6.6 forces the other 51 to average between -8.05 and -2.11, outside the possible range [0.0, None]. |  |
| T1c | infeasible | A.km.risk_beyond_followup | Primary endpoint / Valsartan | Risk table shows patients at risk at t = 48 (368), beyond the stated maximum follow-up 47.4. |  |
| T1c | infeasible | A.km.risk_beyond_followup | Primary endpoint / Non-ARB | Risk table shows patients at risk at t = 48 (343), beyond the stated maximum follow-up 47.4. |  |
| info | flag | info.hr_ci.rounding_rescued | Primary composite | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.002 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Stroke/TIA | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.012 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Heart failure hospitalisation | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.004 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Cardiovascular mortality | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.001 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 68 run, 0 not applicable
- A.hr_ci: 45 run, 0 not applicable
- A.km: 6 run, 0 not applicable
- B.t1: 2 run, 0 not applicable
- C.hr_ci: 9 run, 0 not applicable
- info.hr_ci: 13 run, 0 not applicable

## Assumptions and premises behind the findings

- the subset's values are the same measurements as the full table's
