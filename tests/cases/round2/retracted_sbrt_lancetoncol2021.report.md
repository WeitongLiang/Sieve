# Outcome audit: retracted_sbrt_lancetoncol2021

Zhu X et al. Lancet Oncol 2021;22:1093 (retracted and replaced; this is the replacement)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). 4 item(s) infeasible only under an inferred premise (conditional Tier 1, premise not stated).

Axes: reporting errors 0, outcome-incompatible items 0 (plus 4 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 0.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1c-inferred | infeasible | A.km.greenwood_floor | OS / SBRT+pembro+trametinib | S(12) CI (57.1, 67.7) is narrower than the Greenwood floor G >= (1-S)/(N S) with N=85 allows under every scale (plain, log, log-log). | -0.4757 |
| T1c-inferred | infeasible | A.km.greenwood_floor | OS / SBRT+pembro+trametinib | S(24) CI (0.1, 2.9) is narrower than the Greenwood floor G >= (1-S)/(N S) with N=85 allows under every scale (plain, log, log-log). | -0.4288 |
| T1c-inferred | infeasible | A.km.greenwood_floor | OS / SBRT+gemcitabine | S(12) CI (51.1, 61.9) is narrower than the Greenwood floor G >= (1-S)/(N S) with N=85 allows under every scale (plain, log, log-log). | -0.4782 |
| T1c-inferred | infeasible | A.km.greenwood_floor | PFS / SBRT+pembro+trametinib | S(12) CI (17.8, 25.6) is narrower than the Greenwood floor G >= (1-S)/(N S) with N=85 allows under every scale (plain, log, log-log). | -0.5602 |
| T1c-inferred | infeasible | A.km.greenwood_floor | PFS / SBRT+gemcitabine | S(12) CI (5.2, 11.2) is narrower than the Greenwood floor G >= (1-S)/(N S) with N=85 allows under every scale (plain, log, log-log). | -0.47 |
| info | flag | info.hr_ci.rounding_rescued | OS / CA19-9 response / Responder | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.001 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | PFS / Sex / Female | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.005 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 92 run, 0 not applicable
- A.hr_ci: 122 run, 0 not applicable
- A.km: 17 run, 0 not applicable
- B.subgroup_underdispersion: 12 run, 0 not applicable
- C.hr_ci: 2 run, 0 not applicable
- info.hr_ci: 35 run, 0 not applicable
- info.km: 4 run, 0 not applicable

## Assumptions and premises behind the findings

- Kaplan-Meier with Greenwood or Peto variance (estimator km, variance unknown as extracted); CI symmetric on the plain, log or log-log scale (union); N = arm size at time 0
