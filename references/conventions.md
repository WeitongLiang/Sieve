# Analysis conventions and which bounds survive

"Holds" means the check remains a valid necessary condition under that
convention. When a convention is not stated, the scripts use the version that
holds under every convention in the row set (e.g. D/4 rather than D1·D0/D).

| Convention | Cox bound D1·D0/D | Cox bound D/4 (two- or one-sided) | Log symmetry | Notes |
|---|---|---|---|---|
| Cox partial likelihood, Breslow or Efron ties, model-based variance | holds (needs `hr_model: "cox"`) | holds | holds if Wald is stated | counts may come from a superset of the analysed patients |
| Stratified Cox, Cox with covariates | holds | holds | holds if Wald | precision of the treatment coefficient cannot exceed the unadjusted information |
| Model not stated (log-rank HR, Pike, unknown) | not used | holds: every event adds ≤ 1/4 to the curvature at every β | not checked; asymmetry is a consistency item | |
| Profile-likelihood, LR or score interval | not used | one-sided form on the nearer side of the interval | not applicable | sponsor forest plots often use these |
| Robust/sandwich, weighted (IPW), penalized (Firth), cluster | not applicable | not applicable | holds for Wald | set `weighted`, `penalized` or `covariates` as stated |
| Non-95% interval (alpha spending) | holds with the right z | holds with the right z | holds | record `level` exactly: 97.38, 99.67 |

## Binary and count outcomes

- Crude odds ratio, or logistic regression (stated for an adjusted OR): Var(log OR) ≥ 1/a + 1/(n1−a) + 1/b + 1/(n0−b),
  with or without covariates, also when the fitted sample is a subset of the
  counted one. Not applied to an adjusted OR whose model is not stated (it may be
  Mantel-Haenszel or GEE), or to robust, weighted, penalized or imputed fits.
- Poisson or negative binomial rate ratio (stated): Var(log IRR) ≥ 1/E1 + 1/E0.
  Not applied to quasi-Poisson or robust variances, or with offsets that differ
  from the counted exposure.

## Kaplan-Meier conventions

- Risk tables print the number at risk at t (R(t−)); censoring bounds allow
  for exits exactly at the grid times.
- Endpoint-specific censoring (EFS censored at subsequent therapy) differs
  from OS; do not compare censoring across endpoints.
- Groups defined during follow-up (responders, landmark groups) are not
  closed cohorts: set `time_varying_group` and the KM checks are skipped.
