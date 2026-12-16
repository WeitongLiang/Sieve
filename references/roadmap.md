# Roadmap

## v1.0 (this version)

Rewritten around the report *Clinical trial report*, sections 1-5:
- Cox information bound from event counts (2.1-2.5), with a new one-sided
  form (z / nearer side)² ≤ D/4 for intervals that are not log-symmetric,
  and the two-scenario censoring simulation as a test;
- local similarity test for subgroup HRs within one baseline partition,
  rounding-aware (2.7-2.11);
- censoring counts and the reverse-KM test Q_C (2.12-2.17);
- Table 1 joint similarity by Proschan and Shaw's L² with a stated ρ = 0.75
  correlation bound (replaces the graded Carlisle/Stouffer combination; null
  calibration in `research/validate_l2.py`);
- logistic precision bound and Zelen allocation test (3);
- count summaries, rate-ratio precision bound, distinct-recipient test (4);
- consistency checks, with a stated Fisher test recomputed exactly (5);
- batch mode for collaborators (`run_audit.py folder/ --out results/`,
  `validate_input.py folder/`), `pdf_to_text.py`, `INPUT.md`;
- grading by constraint severity and by each test's own p value (no
  correction across a paper's tests); consistency items capped at Level 1;
  unverifiable premises skipped.

Removed, because their premises can rarely be verified from a paper or they
behaved poorly on real papers: method-dependent HR width rules, LR one-sided
bounds, Jensen envelope, risk-table dual information bound, Greenwood floor on
landmark CIs, design/SAP checks (Schoenfeld, alpha spending, timeline),
count under-dispersion, rate tables and rate differences, graded Carlisle/Stouffer
combination over Table 1 (now descriptive; L² is the graded joint test), subgroup heterogeneity
rarity, p = 1.0000. `research/summary_sensitivity.py` keeps the old
summary-sensitivity code for reference.

## Next

- Calibrate the level thresholds (information ratio 1.25, SD 10%, KM 5 points,
  p-value cut-offs) on a larger set of controls and retracted trials with
  `scripts/calibrate.py`.
- Extend the categorical balance test (1.3) beyond two arms.
- Exact forest similarity for more than 12 rows (now an upper bound on Q).
- Cross-paper inputs for one trial (same patients reported in several papers).
