# Outcome audit: retracted_bezwoda_jco1995

Bezwoda WR, Seymour L, Dansey RD. High-dose chemotherapy with hematopoietic rescue as primary treatment for metastatic breast cancer: a randomized trial. JCO 1995;13:2483 (retracted 2001)

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 8 arithmetic failure(s), soft flags on 0 item(s).

Axes: reporting errors 8, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 0.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.num_le_den | Table 8 Hematologic >grade 2 HD-CNV | Numerator 54 > denominator 45. |  |
| T1 | infeasible | A.cons.pct | Table 4 Lung and pleura CNV | 16/45 = 35.556% but printed 35%. |  |
| T1 | infeasible | A.cons.pct | Table 6 Liver PR CNV | 3/11 = 27.273% but printed 37%. |  |
| T1 | infeasible | A.cons.pct | Table 6 Lung and pleura CR CNV | 1/16 = 6.250% but printed 2%. |  |
| T1 | infeasible | A.cons.pct | Abstract overall response HD-CNV | 43/45 = 95.556% but printed 95%. |  |
| T1 | infeasible | A.cons.prop_ci | CR rate HD-CNV 23/45 (95% CI 36% to 65%) | CI (36, 65) for 23/45 matches no binomial CI convention (Wald, Wilson, with/without continuity correction, Agresti-Coull, Clopper-Pearson, Jeffreys): {'wald': [36.51, 65.72], 'wald_cc': [35.39, 66.83], 'wilson': [37.0, 65.04], 'wilson_cc': [35.98, 66.06], 'agresti_coull': [37.0, 65.04], 'clopper_pearson': [35.77, 66.3], 'jeffreys': [36.82, 65.26]}. |  |
| T1 | infeasible | A.cons.prop_ci | CR rate CNV 2/45 (95% CI 2% to 7%) | CI (2, 7) for 2/45 matches no binomial CI convention (Wald, Wilson, with/without continuity correction, Agresti-Coull, Clopper-Pearson, Jeffreys): {'wald': [0.0, 10.47], 'wald_cc': [0.0, 11.58], 'wilson': [1.23, 14.83], 'wilson_cc': [0.77, 16.36], 'agresti_coull': [0.41, 15.65], 'clopper_pearson': [0.54, 15.15], 'jeffreys': [0.93, 13.5]}. |  |
| T1 | infeasible | A.t1.pct | Table 1 / Estrogen receptor / Negative / CNV | 16/45 = 35.56% but printed 35%. |  |

## Coverage

- A.cons: 82 run, 0 not applicable
- A.count_outcome: 8 run, 0 not applicable
- A.t1: 3 run, 0 not applicable
- B.t1: 3 run, 0 not applicable

## Assumptions and premises behind the findings

