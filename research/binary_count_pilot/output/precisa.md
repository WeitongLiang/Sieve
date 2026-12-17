# Sieve: precisa

PRE.C.I.S.A., Tables 3 and 4.

**Level 0**. no signal among completed checks.

Tests run: 4; smallest p 1; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Audit tests (individual p values, unadjusted)

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| B.count_outcome.occupancy | Falls over 12 months / Control | 117 affected by 353 events among 200 patients, upper tail 1. | p=1 | Tables 3 and 4 |
| B.count_outcome.occupancy | Falls over 12 months / Intervention | 119 affected by 337 events among 203 patients, upper tail 1. | p=1 | Tables 3 and 4 |
| B.count_outcome.variance | Falls over 12 months / Intervention | Small variance, lower tail 1 (19999/19999 draws, plus one, E=337, n=203). | p=1 | Tables 3 and 4 |
| B.count_outcome.variance | Falls over 12 months / Control | Small variance, lower tail 1 (19999/19999 draws, plus one, E=353, n=200). | p=1 | Tables 3 and 4 |

## Logistic and rate precision within bounds

- Falls over 12 months / rate ratio — log-RR SE (widest reading) 0.1471 >= floor 0.0762 (E1 <= 337, E0 <= 353).

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 0, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Table | Family | Distinct conflicts / checked | Systematic |
|---|---|---|---|
| Tables 3 and 4 | A.cons.count_grim | 0/2 | no |
| Tables 3 and 4 | A.count_outcome.mean_vs_any | 0/2 | no |

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| Pass | A.cons.count_grim | Falls over 12 months / Intervention | Printed summaries admit integer counts. |  | Tables 3 and 4 |
| Pass | A.cons.count_grim | Falls over 12 months / Control | Printed summaries admit integer counts. |  | Tables 3 and 4 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Intervention | Mean compatible with the affected proportion(s). |  | Tables 3 and 4 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Control | Mean compatible with the affected proportion(s). |  | Tables 3 and 4 |

