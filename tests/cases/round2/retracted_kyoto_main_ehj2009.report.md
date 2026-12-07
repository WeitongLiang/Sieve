# Outcome audit: retracted_kyoto_main_ehj2009

Sawada T et al. KYOTO HEART Study. Eur Heart J 2009;30:2461 (retracted 2013)

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 1 arithmetic failure(s), soft flags on 4 item(s).

Axes: reporting errors 1, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 0.9035769217933897, soft-flag items 4.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.pct | New diabetes non-ARB (non-diabetic at baseline) | 86/1108 = 7.762% but printed 7.7%. |  |
| soft | flag | C.hr_ci.p_consistency | Dialysis/doubling creatinine | Reported p 0.34666 vs Wald p from HR/CI 0.0523 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | New-onset diabetes | Reported p 0.02817 vs Wald p from HR/CI 0.00757 (discordant) |  |
| soft | flag | C.hr_ci.p_floor | Heart failure | With D1=12, D0=26 and HR 0.65, a Wald p cannot be below 0.209 (LR/score: 0.177); printed 0.20857. [test not known to be Wald] | -0.0007538 |
| soft | flag | C.manual.other | New-onset diabetes rate |  |  |
| info | flag | info.hr_ci.rounding_rescued | Angina pectoris | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.006 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Stroke/TIA | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.025 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Dialysis/doubling creatinine | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.259 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Cardiovascular death | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.107 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | New-onset diabetes | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.284 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 27 run, 0 not applicable
- A.hr_ci: 56 run, 2 not applicable
- A.km: 6 run, 0 not applicable
- A.t1: 2 run, 0 not applicable
- B.t1: 3 run, 0 not applicable
- C.hr_ci: 14 run, 0 not applicable
- C.manual: 1 run, 0 not applicable
- info.hr_ci: 16 run, 0 not applicable

## Assumptions and premises behind the findings

- Wald-type test from an unweighted Cox fit, model-based variance
- PREMISE INFERRED: test taken as Wald or LR (not a score/log-rank test), which the paper does not state
- reported p may come from a stratified log-rank test
