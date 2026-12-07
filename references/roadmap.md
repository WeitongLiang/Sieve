# Roadmap: tests still to develop, by area

Done in v0.2: risk-table information bound (dual certificate, simulation-validated);
Table 1 categorical + exact F + rounding-aware continuous Carlisle (null-validated);
first-look alpha-spending fraction; SMP/SAP planned-vs-reported; sample
downloader, regex pre-extraction, calibration tables. Levels remain uncalibrated.

Done in v0.3 (after the careful-extraction pilot on retracted RCTs): incidence
rate vs person-time; statcheck-style recomputation of chi-square and t;
landmark vs total events; calendar timeline of follow-up; eligibility-range SD
checks (Bhatia-Davis and log-concave); symmetric method-unknown rule;
jats_to_text.py for reading XML.

Done in v0.4.1 (round 2, 19 papers; see tests/cases/round2/SUMMARY.md):
pooled mean/SD of disjoint groups (also across papers on one trial), common
person-time and composite-vs-component PT for rate tables, NNT vs 1/ARD,
person-time floor from the risk table, stated one-sided p values, several Table 1
blocks, time-varying KM groups, non-exhaustive partitions as info, one item for a
follow-up contradiction shown in both arms.

Next from round 2: cross-paper partitions as a first-class input (same trial,
several papers); landmark lattice k/N when censoring is known to be zero (SBRT 2-y
OS 1.5%); "HR equals crude count ratio in every row" as a soft pattern (VART);
calibrate the systematic-arithmetic rule on counts, not rates.

Done in v0.4 (borrowed from the survival/count handbook, re-derived and
re-implemented): verdict vocabulary infeasible / not_excluded /
cannot_determine (nothing "passes"); premise none / stated / inferred on every
Tier-A finding, with inferred premises graded below Tier 1; floating-point
boundary guard; exact rational arithmetic for integer checks; maximum-p rule
for Tier B (subgroup under-dispersion, Carlisle continuous test - now ~0.6%
rejections at nominal 5% in the null simulation, i.e. valid but
conservative); union over ambiguous readings (`run_audit.py --variants`);
Greenwood floor on landmark CIs (union over plain/log/log-log; T1c only for
a stated KM estimator); count-outcome module (C-B1..B7, joint integer
programme, under-dispersion T3) with brute-force validation.

Next from the handbook (not yet implemented):
- (1) Joint multi-landmark engine (S-C): DP over risk-table intervals with
  exact rationals; catches landmark pairs that are feasible one by one but
  not together. Collapse theorem: adds nothing when only one landmark.
- (1) Lattice before the first censoring (S = 1 - j/N exactly) and "median is
  an event time" (S-B4); needs the time of first censoring from the risk table.
- (1) PFS <= OS at every common landmark and median; person-time bounded
  by the risk table (trapezoid between R(t_k) and R(t_k+1)) (S-B8).
- (1) Cross-report identity: same trial, same data cut-off, same convention
  -> HR, CI, medians must agree within rounding across abstract / text /
  figure / supplement / companion papers.
- (2) CI too WIDE (Tier 2): width far above the risk-table information
  maximum; needs simulation-calibrated tolerance.
- (2) Count C-D plausibility: zero proportion vs negative-binomial prediction
  from mean and SD; dispersion too similar across arms; terminal-digit
  heaping (raw measurements only).
- (3) Simultaneous confidence band from summaries (S-E): inference tool,
  not a screen.

From the Sato / Bezwoda round:
- (1) Author- or group-level aggregation: pool Tier-B baseline evidence and
  look for numbers shared across a group's trials (Bolland 2016 approach).
- (1) NNT / ARR / RR mutual consistency, with a union over crude vs KM-based
  readings.
- (2) Mid-p version of the categorical similarity test, calibrated by
  simulation (the exact version is valid but very conservative).

Beyond the handbook (other outcome types, same discipline):
- (1) Continuous outcomes: mean difference CI vs arm SDs and n (unadjusted
  t/Welch: T1c when stated; ANCOVA can legitimately be narrower, so soft);
  change-from-baseline SD vs baseline and follow-up SDs (|s1 - s2| <= s_change
  <= s1 + s2, Tier A); bounded scales (Bhatia-Davis on the outcome).
- (1) Responder analyses: % achieving a threshold vs mean and SD
  (Cantelli / Chebyshev one-sided bounds are Tier A).
- (2) Binary outcomes: risk difference / RR / OR / NNT mutual consistency
  (partly in consistency.ratios); Wald floor for log OR, 1/a+1/b+1/c+1/d.

Next from the pilot:
- (1) CONSORT arithmetic (screened, randomised, analysed, withdrawn) as
  partitions + cross_refs; PREVENT-TAHA8 was retracted partly for an
  enrolment discrepancy.
- (1) Figure access: run fetch_samples.py locally (PDF), or read figures in
  the browser, so forest plots and risk tables can be extracted.
- (2) Median follow-up vs mean follow-up implied by person-years and the
  accrual window.

Priority: (1) high value / low cost, (2) medium, (3) research.

## HR and CI
- (1) Arm-specific Jensen LR envelope with covariates: prove or mark.
- (1) Stratified log-rank p vs HR/CI: calibrated tolerance from simulation
  instead of the current factor-3 soft rule.
- (2) Rounding-aware rarity of information ratio near 1 (needs simulation
  model of allocation, accrual, censoring; memo section 10).
- (2) HR vs median ratio vs landmark difference under exponential/Weibull
  envelopes (soft).

## KM summaries (risk table, landmarks, medians)
- (1) Extend the risk-table bound to LR intervals (envelope along the path
  b + u*delta) and to stratified HRs when per-stratum risk tables exist.
- (1) Interval event bounds between consecutive risk-table times combined with
  landmark S(t) (memo 8.1).
- (2) Median CI (Brookmeyer-Crowley) consistency with risk table.
- (3) Generative smoothness test (needs event-time model; Tier B).

## Table 1 (baseline)
- (1) Similarity tail for categorical variables: exact conditional
  (hypergeometric) distribution or mid-p so discreteness is handled.
- (2) Power of the max-p Carlisle test is low with 1-decimal rounding; a
  rounding-aware Monte Carlo (Carlisle 2015) could be a sharper but still
  valid alternative.
- (2) Stratification-aware null (simulate stratified block randomisation).
- (2) SD GRIMMER-type check for integer data (age in years).
- (3) Author-level aggregation across papers (Carlisle 2017).

## Outcome rarity
- (1) Zero / few AE discontinuations vs trial-class reference rates
  (rare_count implemented; need reference-rate table with sources).
- (2) Efficacy-toxicity coupling (needs explicit model; research).

## Design / SAP / protocol
- (1) Alpha spending at later looks (recursive numerical integration).
- (1) Automatic Table-1 extraction from JATS XML tables.
- (2) Registry scraping (ClinicalTrials.gov MCP) into `design.registry`.

## Supplement / derivations
- (2) Systematic extraction of supplement tables into cross_refs.
- (3) Symbolic re-derivation of appendix formulas.

## Calibration
- (1) Build a labelled corpus: Zenodo register of confirmed errors
  (records/24752563), retracted trials (LungTIME-C01), clean controls
  (NIAGARA, CheckMate 816, ...). Measure false-positive rate per tier and
  per level; adjust thresholds in run_audit.grade.
- (1) Double extraction by two AI passes; measure extraction error rate.
