# Outcome audit: retracted_lungtime_natmed2025

Huang Z et al. LungTIME-C01. Nat Med 2025 (retracted)

**Level 3 - prioritise for human verification** (provisional, uncalibrated). 5 distinct items are infeasible at outcome level (T1/T1c).

Axes: reporting errors 1, outcome-incompatible items 5 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 4.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.partition | PFS forest: PD-L1 | Subgroup events sum to 173, overall is 172. | -1 |
| T1 | infeasible | A.hr_ci.lr_onesided | PFS / Liver mets / With | One side of the CI is closer to the HR than any likelihood-ratio interval with D=16 allows (needs >= 0.97998 each side). | -0.4419 |
| T1 | infeasible | A.hr_ci.lr_onesided | PFS / PD-L1 / <1% | One side of the CI is closer to the HR than any likelihood-ratio interval with D=75 allows (needs >= 0.45263 each side). | -0.07162 |
| T1 | infeasible | A.hr_ci.lr_onesided | PFS / PD-L1 / 1-49% | One side of the CI is closer to the HR than any likelihood-ratio interval with D=54 allows (needs >= 0.53343 each side). | -0.4846 |
| T1 | infeasible | A.hr_ci.lr_onesided | OS / PD-L1 / <1% | One side of the CI is closer to the HR than any likelihood-ratio interval with D=58 allows (needs >= 0.51471 each side). | -0.003886 |
| T1 | infeasible | A.hr_ci.lr_onesided | OS / Tumour burden / >=80 mm | One side of the CI is closer to the HR than any likelihood-ratio interval with D=63 allows (needs >= 0.49386 each side). | -0.004316 |
| T1 | infeasible | A.hr_ci.wald_symmetry | PFS / Liver mets / With | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.2259 |
| T1 | infeasible | A.hr_ci.wald_symmetry | PFS / PD-L1 / <1% | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.09477 |
| T1 | infeasible | A.hr_ci.wald_symmetry | PFS / PD-L1 / 1-49% | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.005818 |
| T1 | infeasible | A.hr_ci.wald_symmetry | OS / PD-L1 / <1% | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). | -0.03848 |
| T1 | infeasible | A.hr_ci.wald_width_total | OS / Tumour burden / >=80 mm | CI too narrow for the reported events (total bound): max feasible log-width 0.97910 < required 0.98773. | -0.008633 |
| soft | flag | C.hr_ci.method_dependent | PFS / Histology / Squamous | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.method_dependent | PFS / Liver mets / Without | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.wald_symmetry | PFS / Histology / Squamous | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [Wald only; standard LR interval not excluded] | -0.0007921 |
| soft | flag | C.hr_ci.wald_symmetry | PFS / Liver mets / Without | HR is not the geometric midpoint of the CI for any values inside the rounding cells (log-Wald intervals are symmetric). [Wald only; standard LR interval not excluded] | -0.0203 |
| soft | flag | C.km.no_early_censoring | PFS / Early ToD | Summaries force zero censoring by t=12; plausible only with complete early follow-up (cf. LungTIME retraction notice). |  |
| soft | flag | C.km.no_early_censoring | PFS / Late ToD | Summaries force zero censoring by t=12; plausible only with complete early follow-up (cf. LungTIME retraction notice). |  |

## Coverage

- A.cons: 52 run, 0 not applicable
- A.hr_ci: 172 run, 0 not applicable
- A.km: 12 run, 0 not applicable
- B.subgroup_underdispersion: 26 run, 0 not applicable
- C.hr_ci: 6 run, 0 not applicable
- C.km: 2 run, 0 not applicable
- info.hr_ci: 60 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- likelihood-ratio interval
