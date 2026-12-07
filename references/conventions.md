# Analysis conventions and which bounds survive

Source: outcome_audit_memo.pdf sections 2-4, 6. "Holds" means the Tier-A
check remains a valid necessary condition.

| Convention | Wald symmetry | Width bound s^2 >= 4/D, 1/D1+1/D0 | LR one-sided bound | Notes |
|---|---|---|---|---|
| Unstratified Cox, Breslow or Efron ties, model variance | holds | holds | holds (if CI is LR) | Efron: shares are substep shares |
| Stratified Cox | holds | holds (within-stratum argument) | holds | |
| Cox with covariates | holds | holds (precision <= I_bb) | holds via fixed-nuisance argument | Jensen envelope (eq. 10) proven only for treatment-only fit |
| Exact partial likelihood ties | holds | not proven | not proven | treat width checks as not applicable |
| Robust/sandwich variance | holds | **not applicable** | n/a | |
| Weighted (IPW), penalized (Firth), cluster | holds for Wald | **not applicable** | not applicable | |
| Profile-likelihood CI | **not applicable** (asymmetric) | n/a | holds | sponsor forest plots often use this |
| Score/exact/bootstrap CI | not applicable | not applicable | not applicable | mark ci_method "other" |
| Recurrent events / multiple events per patient | holds | D <= n fails; width bound needs care | | |
| Non-95% CI (alpha-spending) | holds | holds with correct z | holds with correct z | e.g. 97.38%, 99.67% |
| HR from log-rank (O-E)/V or Pike | not a Cox Wald interval; symmetric on log scale | bound applies to V: V <= D/4 | | |

## Kaplan-Meier boundary conventions (memo section 6)

- Censoring bounds need R(t+) = number remaining after exits through t. Risk
  tables usually print the number at risk at t (i.e. R(t-)). Use `r_slack` to
  allow for exits exactly at t when ties at grid times are plausible.
- Risk-table column times must be read from the axis; when inferred from
  layout, record `times_note` and treat failures as needing verification.
- Endpoint-specific censoring: EFS that censors at subsequent therapy will have
  much more censoring than OS; do not compare across endpoints.
