# Outcome audit: retracted_cooperate_lancet2003

Nakao N et al. COOPERATE. Lancet 2003;361:117 (retracted 2009)

**Level 3 - prioritise for human verification** (provisional, uncalibrated). 2 distinct items are infeasible at outcome level (T1/T1c).

Axes: reporting errors 13, outcome-incompatible items 2 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 11.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.cross_ref | Glomerular denominator, combination (text 6/58 vs Table 1 57) | Same quantity printed differently: {'text': '58', 'Table 1': '57'} |  |
| T1 | infeasible | A.cons.cross_ref | Glomerular denominator, losartan (text 13/57 vs Table 1 58) | Same quantity printed differently: {'text': '57', 'Table 1': '58'} |  |
| T1 | infeasible | A.cons.pct | Primary combination | 10/85 = 11.765% but printed 11%. |  |
| T1 | infeasible | A.cons.pct | Primary trandolapril | 20/85 = 23.529% but printed 23%. |  |
| T1 | infeasible | A.cons.pct | Alpha-blocker use | 139/263 = 52.852% but printed 58%. |  |
| T1 | infeasible | A.cons.pct | Hypertension trandolapril | 79/86 = 91.860% but printed 93%. |  |
| T1 | infeasible | A.cons.pct | Low responders losartan | 11/89 = 12.360% but printed 13%. |  |
| T1 | infeasible | A.cons.pct | ACE DD losartan | 9/89 = 10.112% but printed 11%. |  |
| T1 | infeasible | A.cons.pct | ACE II trandolapril | 34/86 = 39.535% but printed 39%. |  |
| T1 | infeasible | A.hr_ci.lr_jensen | Primary, combination vs losartan | LR interval incompatible with arm-specific event split (Jensen envelope, memo eq. 10). |  |
| T1 | infeasible | A.hr_ci.lr_jensen | Primary, combination vs trandolapril | LR interval incompatible with arm-specific event split (Jensen envelope, memo eq. 10). |  |
| T1 | infeasible | A.hr_ci.lr_onesided | Primary, combination vs losartan | One side of the CI is closer to the HR than any likelihood-ratio interval with D=30 allows (needs >= 0.71568 each side). | -0.1507 |
| T1 | infeasible | A.hr_ci.lr_onesided | Primary, combination vs trandolapril | One side of the CI is closer to the HR than any likelihood-ratio interval with D=30 allows (needs >= 0.71568 each side). | -0.189 |
| T1 | infeasible | A.hr_ci.wald_symmetry | Primary, combination vs losartan | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.1245 |
| T1 | infeasible | A.hr_ci.wald_symmetry | Primary, combination vs trandolapril | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.08994 |
| T1 | infeasible | A.t1.pct | Table 1 / Hypertension / Hypertension / Trandolapril | 79/86 = 91.86% but printed 93%. |  |
| T1 | infeasible | A.t1.pct | Table 1 / Low responders / Low responders / Losartan | 11/89 = 12.36% but printed 13%. |  |
| T1 | infeasible | A.t1.pct | Table 1 / ACE DD / ACE DD / Losartan | 9/89 = 10.11% but printed 11%. |  |
| T1 | infeasible | A.t1.pct | Table 1 / ACE II / ACE II / Trandolapril | 34/86 = 39.53% but printed 39%. |  |
| soft | flag | C.hr_ci.p_consistency | Primary, combination vs trandolapril | Reported p 0.018 vs Wald p from HR/CI 0.00247 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Age per 10 y | Reported p 0.009 vs Wald p from HR/CI 0.198 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Change in proteinuria per 10% | Reported p 0.022 vs Wald p from HR/CI 0.1 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Antiproteinuric response | Reported p 0.039 vs Wald p from HR/CI 0.573 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Diuretics | Reported p 0.043 vs Wald p from HR/CI 0.444 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Overall (Table 3) | Reported p 0.031 vs Wald p from HR/CI 0.11 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Proteinuria <1 g | Reported p 0.049 vs Wald p from HR/CI 0.534 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Proteinuria 1-3 g | Reported p 0.029 vs Wald p from HR/CI 0.00139 (discordant) |  |
| soft | flag | C.hr_ci.p_consistency | Proteinuria >=3 g | Reported p 0.033 vs Wald p from HR/CI 0.00957 (discordant) |  |
| soft | flag | C.hr_ci.wald_symmetry | Combination (multivariable, Table 2) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.08994 |
| soft | flag | C.hr_ci.wald_symmetry | Age per 10 y | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.1593 |
| soft | flag | C.hr_ci.wald_symmetry | Baseline GFR >=45 vs <45 | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.02419 |
| soft | flag | C.hr_ci.wald_symmetry | Change in proteinuria per 10% | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.2109 |
| soft | flag | C.hr_ci.wald_symmetry | Antiproteinuric response | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.5961 |
| soft | flag | C.hr_ci.wald_symmetry | Diuretics | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.3926 |
| soft | flag | C.hr_ci.wald_symmetry | Overall (Table 3) | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.7125 |
| soft | flag | C.hr_ci.wald_symmetry | Proteinuria <1 g | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.006275 |
| soft | flag | C.hr_ci.wald_symmetry | Proteinuria 1-3 g | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.09598 |
| soft | flag | C.hr_ci.wald_symmetry | Proteinuria >=3 g | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [CI method unknown and D missing: LR check impossible] | -0.02133 |

## Coverage

- A.cons: 73 run, 0 not applicable
- A.hr_ci: 8 run, 10 not applicable
- A.km: 8 run, 0 not applicable
- A.t1: 4 run, 0 not applicable
- B.t1: 1 run, 0 not applicable
- C.hr_ci: 22 run, 0 not applicable
- info.hr_ci: 2 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- likelihood-ratio interval
- treatment-only scalar fit (envelope not proven with covariates)
- reported p may come from a stratified log-rank test
