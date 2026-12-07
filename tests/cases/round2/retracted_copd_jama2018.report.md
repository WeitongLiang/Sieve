# Outcome audit: retracted_copd_jama2018

Aboumatar H et al. JAMA 2018;320:2335 (retracted and replaced 2019; original version)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). 1 item is infeasible at outcome level (T1/T1c).

Axes: reporting errors 8, outcome-incompatible items 1 (plus 0 under an inferred premise), rarity p (Bonferroni) 0.6178800775401401, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.partition | Study total 237 events >= events among 6-month survivors (81 and 157 forced by means 0.72x113 and 1.40x112) | Subgroup n sum to 238, overall is 237. | -1 |
| T1 | infeasible | A.cons.pct | White usual care | 98/120 = 81.667% but printed 81.6%. |  |
| T1 | infeasible | A.cons.pct | Education <12 usual care | 44/120 = 36.667% but printed 36.6%. |  |
| T1 | infeasible | A.cons.pct | Has helper intervention | 77/120 = 64.167% but printed 64.7%. |  |
| T1 | infeasible | A.cons.pct | LTFU usual care | 16/120 = 13.333% but printed 14%. |  |
| T1 | infeasible | A.km.censoring_bounds | First COPD acute care event or death / Usual care | No integer censoring count by t=180 is compatible with n=120, R=54, S=0.43 (bounds 0 > -5). | -5 |
| T1 | infeasible | A.t1.pct | Table 1 / White / White / Usual care | 98/120 = 81.67% but printed 81.6%. |  |
| T1 | infeasible | A.t1.pct | Table 1 / Education <12 / Education <12 / Usual care | 44/120 = 36.67% but printed 36.6%. |  |
| T1 | infeasible | A.t1.pct | Table 1 / Has helper / Has helper / Intervention | 77/120 = 64.17% but printed 64.7%. |  |
| soft | flag | A.km.risk_table_start | First COPD acute care event or death / Usual care | At risk at t=0 (119) < randomised n (120); check whether the curve is ITT. | 1 |

## Coverage

- A.cons: 48 run, 0 not applicable
- A.count_outcome: 4 run, 0 not applicable
- A.hr_ci: 4 run, 4 not applicable
- A.km: 6 run, 0 not applicable
- A.t1: 3 run, 0 not applicable
- B.count_outcome: 0 run, 2 not applicable
- B.t1: 2 run, 0 not applicable
- C.hr_ci: 4 run, 0 not applicable

## Assumptions and premises behind the findings

- no delayed entry
- R(t) treated as number remaining after exits through t (risk-table boundary convention matters, memo 6)
- ordinary KM on the same analysis population
