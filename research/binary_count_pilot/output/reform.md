# Sieve: reform

REFORM, Results and Table 2.

**Level 0**. no signal among completed checks.

Tests run: 4; smallest p 1; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Audit tests (individual p values, unadjusted)

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| B.count_outcome.occupancy | Falls over 12 months / Intervention | 245 affected by 661 events among 484 patients, upper tail 1. | p=1 | Results and Table 2 |
| B.count_outcome.maximum | Falls over 12 months / Intervention | Small maximum, lower tail 1 (19999/19999 draws, plus one, E=661, n=484). | p=1 | Results and Table 2 |
| B.count_outcome.occupancy | Falls over 12 months / Usual care | 284 affected by 762 events among 508 patients, upper tail 1. | p=1 | Results and Table 2 |
| B.count_outcome.maximum | Falls over 12 months / Usual care | Small maximum, lower tail 1 (19999/19999 draws, plus one, E=762, n=508). | p=1 | Results and Table 2 |

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 0, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Table | Family | Distinct conflicts / checked | Systematic |
|---|---|---|---|
| Results and Table 2 | A.count_outcome.support | 0/2 | no |
| Results and Table 2 | A.count_outcome.mean_vs_any | 0/2 | no |

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Intervention | Mean compatible with the affected proportion(s). |  | Results and Table 2 |
| Pass | A.count_outcome.mean_vs_any | Falls over 12 months / Usual care | Mean compatible with the affected proportion(s). |  | Results and Table 2 |
| Pass | A.count_outcome.support | Falls over 12 months / Intervention | Maximum compatible with an integer count. |  | Results and Table 2 |
| Pass | A.count_outcome.support | Falls over 12 months / Usual care | Maximum compatible with an integer count. |  | Results and Table 2 |

## Checks that could not run

- A.count_outcome.precision: 1

