# Sieve: best

BEST at Home, Table 3.

**Level 0**. no signal among completed checks.

Tests run: 6; smallest p 0.999; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Audit tests (individual p values, unadjusted)

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| B.count_outcome.maximum | Falls over 12 months / Control | Small maximum, lower tail 0.99855 (19970/19999 draws, plus one, E=129, n=289). | p=0.999 | Table 3 |
| B.count_outcome.occupancy | Falls over 12 months / Control | 78 affected by 129 events among 289 patients, upper tail 1. | p=1 | Table 3 |
| B.count_outcome.occupancy | Falls over 12 months / Exercise | 79 affected by 138 events among 290 patients, upper tail 1. | p=1 | Table 3 |
| B.count_outcome.variance | Falls over 12 months / Exercise | Small variance, lower tail 1 (19999/19999 draws, plus one, E=138, n=290). | p=1 | Table 3 |
| B.count_outcome.maximum | Falls over 12 months / Exercise | Small maximum, lower tail 1 (19999/19999 draws, plus one, E=138, n=290). | p=1 | Table 3 |
| B.count_outcome.variance | Falls over 12 months / Control | Small variance, lower tail 1 (19999/19999 draws, plus one, E=129, n=289). | p=1 | Table 3 |

## Logistic and rate precision within bounds

- Falls over 12 months / rate ratio — log-RR SE (widest reading) 0.1818 >= floor 0.1225 (E1 <= 138, E0 <= 129).

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 0, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Table | Family | Distinct conflicts / checked | Systematic |
|---|---|---|---|
| Table 3 | A.count_outcome.support | 0/2 | no |
| Table 3 | A.cons.count_grim | 0/2 | no |
| Table 3 | A.count_outcome.mean_vs_any | 0/2 | no |

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| Pass | A.cons.count_grim | Falls over 12 months / Exercise | Printed summaries admit integer counts. |  | Table 3 |
| Pass | A.cons.count_grim | Falls over 12 months / Control | Printed summaries admit integer counts. |  | Table 3 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Exercise | Mean compatible with the affected proportion(s). |  | Table 3 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Control | Mean compatible with the affected proportion(s). |  | Table 3 |
| Pass | A.count_outcome.support | Falls over 12 months / Exercise | Maximum compatible with an integer count. |  | Table 3 |
| Pass | A.count_outcome.support | Falls over 12 months / Control | Maximum compatible with an integer count. |  | Table 3 |

