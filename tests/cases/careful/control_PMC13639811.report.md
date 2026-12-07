# Outcome audit: control_PMC13639811

Hauser SL et al. Ten Years of Ocrelizumab in Relapsing MS (OPERA I/II pooled), JAMA Neurol 2026, PMC13639811

**Level 1 - probable reporting/typographical issue** (provisional, uncalibrated). 5 arithmetic failure(s), soft flags on 1 item(s).

Axes: reporting errors 5, outcome-incompatible items 0 (plus 0 under an inferred premise), rarity p (Bonferroni) 1.0, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.cross_ref | Patients exposed to OCR (DBP + OLE) | Same quantity printed differently: {'Safety text': 1448, 'Table 2 header': 1488} |  |
| T1 | infeasible | A.cons.cross_ref | Malignancy excl. NMSC, crude rate CI per 100 PY | Same quantity printed differently: {'Text': '0.29 (0.20-0.41)', 'Table 2': '0.29 (0.33-0.59)'} |  |
| T1 | infeasible | A.cons.partition | EDSS at baseline / IFN-OCR all | Subgroup n sum to 828, overall is 829. | -1 |
| T1 | infeasible | A.cons.pct | Sex Male / OCR-OCR OLE completers | 165/438 = 37.671% but printed 36.7%. |  |
| T1 | infeasible | A.cons.rate_ci_contains | Table 2 AE rates / OCR DBP+OLE / Malignancies excl. NMSC | Rate 0.29 lies outside its own CI (0.33-0.59). |  |
| soft | flag | C.count_outcome.rate_common_pt | Table 2 AE rates / OCR DBP | Rows counted over the same exposure cannot share one person-time (e.g. 'Table 2 AE rates / OCR DBP / Serious AEs' vs 'Table 2 AE rates / OCR DBP / Serious pneumonia'). |  |

## Coverage

- A.cons: 106 run, 0 not applicable
- A.count_outcome: 70 run, 0 not applicable
- A.hr_ci: 5 run, 5 not applicable
- B.count_outcome: 8 run, 0 not applicable
- C.count_outcome: 1 run, 0 not applicable
- C.hr_ci: 5 run, 0 not applicable

## Assumptions and premises behind the findings

- these rows use the same person-time denominator (multiple occurrences counted, not time to first event)
