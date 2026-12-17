# Sieve: zhang_icu

Zhang et al. 2022, ICU transport, Tables 2-4 (retracted).

**Level 3**. strong constraint violation: Auxiliary ventilation (A.logistic.precision). strong constraint violation: Medicines and supplies (A.logistic.precision).

Tests run: 0; smallest p none; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Constraint violations

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| A.logistic.precision | Auxiliary ventilation | Published log OR SE 0.052897 (widest reading 0.05311); logistic lower bound (four cells) 0.41593; information ratio 61.3. | strong | Tables 2-4 |
| A.logistic.precision | Medicines and supplies | Published log OR SE 0.23497 (widest reading 0.23508); logistic lower bound (four cells) 0.45194; information ratio 3.7. | strong | Tables 2-4 |

## Logistic and rate precision within bounds

- Transport tool — Published log OR SE 0.94201 (widest reading 0.94209); logistic lower bound (four cells) 0.46312; information ratio 0.242.
- Carrying line — Published log OR SE 0.56294 (widest reading 0.56305); logistic lower bound (four cells) 0.42422; information ratio 0.568.

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 0, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| Skipped | A.cons.ratio | Auxiliary ventilation | Crude reconstruction omitted for a fitted or adjusted effect. |  | Tables 2-4 |
| Skipped | A.cons.ratio | Transport tool | Crude reconstruction omitted for a fitted or adjusted effect. |  | Tables 2-4 |
| Skipped | A.cons.ratio | Medicines and supplies | Crude reconstruction omitted for a fitted or adjusted effect. |  | Tables 2-4 |
| Skipped | A.cons.ratio | Carrying line | Crude reconstruction omitted for a fitted or adjusted effect. |  | Tables 2-4 |

## Checks that could not run

- A.cons.ratio: 4

## Assumptions behind the findings

- Unweighted logistic MLE with intercept and treatment main effect, unit-coded binary exposure in the counted sample or a subset, model-based Wald CI.

