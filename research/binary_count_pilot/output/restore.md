# Sieve: restore

RESTORE, Table 5.

**Level 0**. no signal among completed checks.

Tests run: 2; smallest p 1; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Audit tests (individual p values, unadjusted)

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| B.count_outcome.occupancy | Falls over 12 months / Intervention | 72 affected by 131 events among 168 patients, upper tail 1. | p=1 | Table 5 |
| B.count_outcome.occupancy | Falls over 12 months / Control | 70 affected by 129 events among 168 patients, upper tail 1. | p=1 | Table 5 |

## Logistic and rate precision within bounds

- Falls over 12 months / rate ratio — log-RR SE (widest reading) 0.1721 >= floor 0.1240 (E1 <= 131, E0 <= 129).

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 0, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Table | Family | Distinct conflicts / checked | Systematic |
|---|---|---|---|
| Table 5 | A.count_outcome.mean_vs_any | 0/2 | no |

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Intervention | Mean compatible with the affected proportion(s). |  | Table 5 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Control | Mean compatible with the affected proportion(s). |  | Table 5 |

