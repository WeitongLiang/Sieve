# Careful-extraction test on the downloaded samples (2026-12-07)

All levels are provisional (uncalibrated). "Outcome A" = distinct rows failing
an outcome-level Tier-A check; "reporting" = arithmetic / typo-type failures.

| Paper | Set | Level | Outcome A | Reporting | Main findings | Published retraction reason |
|---|---|---|---|---|---|---|
| KYOTO HEART LVH sub-analysis, Circ J 2011 (PDF) | retracted | 2 (v0.3: 3) | 0 (+9 inferred-premise) | 16 | 21 forest-plot rows: CIs are log-symmetric and the printed p equal the Wald p implied by the CIs, yet 8 rows are narrower than the information bound for their printed event counts and 6 p values are below the minimum the events allow; 16 of 42 Table 1/2 p values cannot be reproduced from the printed counts by Pearson, Yates or Fisher; 3 of 38 four-decimal p values printed as 1.0000 (P = 1e-9) | Part of the valsartan (Diovan) data-manipulation case |
| PMC9526592, TEVAR, Disease Markers 2022 | retracted | 3 | 2 | 3 | Median survival "reached" in both arms although 2-year survival is 66.7% and 86.7% with complete 2-year follow-up; adverse-event components do not add up; generic sample-size sentence shared with another paper | Hindawi paper-mill retraction |
| PMC9586802, anlotinib, Disease Markers 2022 | retracted | 3 | 1 | 4 | Complete 2-year survival impossible given enrolment to Dec 2021 and publication Oct 2022; wrong percentages; chi-square 10769 | Hindawi paper-mill retraction |
| PMC12570275, PREVENT-TAHA8, BMJ 2025 | retracted | 1 | 0 | 4 | Impossible percentages; rates computed with another endpoint's person-time; age SD incompatible with 18-65 eligibility under log-concavity; v0.4: 3-year HF incidence CI (1.99-9.50%) narrower than the Greenwood floor allows for N = 136 on every scale (soft, because the estimator - KM vs cumulative incidence - is not stated) | Data integrity, ineligible ages, enrolment discrepancy |
| PMC8108047, homeopathy NSCLC, Oncologist 2020 | retracted | 1 | 0 | 1 | Enrolment "stopped at interim analysis" with 64 of 140 planned events; post-randomisation exclusions described as ITT; a Fisher p not reproducible | Retracted (reason not checked here) |
| PMC7734005, KEYNOTE-024 Japan, Cancer Sci 2020 | retracted | 0 | 0 | 0 | nothing | Too many corrections; republished |
| PMC6506578, probiotics reflux, WJG 2019 | retracted | 0 | 0 | 0 | nothing (forest plot and KM figure not available: PMC distributes no PDF for retracted articles) | not checked |
| PIVOTAL update, J Clin Oncol 2026 (PDF, risk tables with censored counts) | control | 0 | 0 | 0 | risk tables, events, landmarks and HR/CI all consistent | - |
| FRAGILE, Circulation 2026 | control | 1 | 0 | 3 | as-treated OPCAB events printed 24 (11.1%) of 244; 27 reproduces 11.1% and RR 1.40 (honest copy error) | - |
| NIAGARA, CheckMate 816 (earlier) | control | 1, 0 | 0 | 1, 0 | one typo (NIAGARA 136/553) | - |

Not survival studies, not extracted: PMC9484925, PMC9532130, PMC9584717,
PMC9588327 (Disease Markers; "HR" = heart rate), PMC10122167 (esketamine).

What changed in the code because of this test
- KM risk tables printed as "at risk (censored)": convention is R(t-) with
  censored counts cumulative through t; a first version assumed R(t+) and
  produced false failures on the clean PIVOTAL trial.
- Log-rank p values are not bound by the arm-specific information limit;
  only the D/4 floor is used, softly (PIVOTAL DMFS).
- Wald-only failures are Tier A only when the CI construction is stated or
  can be inferred (log-symmetric CI with matching Wald p, as in KYOTO HEART).
- The Jensen LR envelope is not applied to covariate-adjusted HRs.
- Fisher exact added as a candidate test for 2x2 tables.

Re-grade under the v0.4 judgement discipline (verdicts infeasible / not
excluded / cannot be determined; premise none / stated / inferred; max-p for
Tier B)
- KYOTO HEART drops from Level 3 to Level 2. Its 9 outcome-level failures all
  rest on premises the paper does not state: Wald CIs (inferred from
  symmetry + matching p) and "p is not from a score / log-rank test". Under
  either premise the rows are infeasible; without them they are not
  excluded. The Tier-B p = 1.0000 finding (P = 1e-8) and the 16
  irreproducible table p values are unaffected. A human who confirms from the
  paper or SAP that the forest plot used Cox Wald statistics would move it
  back to Level 3.
- PREVENT-TAHA8 gains a soft Greenwood-floor flag; level unchanged.
- All other levels unchanged; the controls (PIVOTAL, FRAGILE, NIAGARA,
  CheckMate 816) gained no finding from the new checks.

## v0.4 test on the downloaded samples (2026-12-07)

Automatic pass (regex draft extraction, all 41 XML articles): 40 at level 0,
1 control at level 1 (one Wald-symmetry flag). As before, the regex draft
extracts almost nothing the new modules can use; it only shows that the new
checks raise no false alarms on drafts.

Careful extraction of three more controls, chosen because they contain the
new outcome types:

| Paper | Set | Level | What was checked | Findings |
|---|---|---|---|---|
| Ocrelizumab 10-year OPERA I/II, JAMA Neurol 2026 (PMC13639811) | control | 1 | 45 Poisson rate CIs in Table 2 (rate per 100 PY, union exact / mid-p / Byar / Wald / log-Wald), common person-time within each arm, lesion counts (count module), 76 percentages, 27 partitions, 5 HR rows | All rate CIs reproducible; the 12 multiple-occurrence rows of the IFN arm pin one common person-time (1398-1399 PY); 10 813.5 PY reproduces every DBP+OLE row. Honest typos: "Excluding NMSC 0.29 (0.33-0.59)" (CI copied from the row above; text gives 0.20-0.41), exposed n 1448 vs 1488, male 165/438 printed 36.7% (37.7%), EDSS categories sum to 828 of 829. Soft: OCR-arm serious-AE and serious-pneumonia rows need person-times about 0.1% apart. |
| mAFA-II + MIRACLE-AF pooled IPD (PMC13653501) | control | 0 | 9 Poisson rate differences with CI and p (branch-and-bound over the unknown person-times), 33 chi-square and 3 t tests of Table 1, 69 percentages | Everything reproducible. Perturbing one printed number (lower CI, p or RD) is caught as infeasible. |
| ICWIP adjuvant icotinib, 2026 (PMC13522608) | control | 0 | 14 HR rows (2 with events: arm bound, LR bound, p floor), Greenwood floor on two 5-year OS CIs, 32 percentages, 6 partitions | Nothing. Observation: the 5-year OS CIs (88.6%, 57.9-97.5; N = 66, 16 deaths) are unusually wide - the "CI too wide" check is not built yet. |

Code changes prompted by this round
- Rate CIs: added mid-p exact and Byar to the convention union, and made
  approximate limits interval-valued (a first version wrongly excluded the
  ocrelizumab serious-AE row: 6.29 (5.82-6.78) with 10 813.5 PY is the exact
  Garwood interval for 680 events).
- A rate-CI mismatch when both events and person-time are printed is
  arithmetic (A.cons.rate_ci_poisson), not outcome-level: in PREVENT-TAHA8 it
  repeats the known "person-time of another endpoint" error and must not lift
  the paper to level 3.
- A mismatch that disappears within 0.1 of the last printed digit
  (truncation instead of rounding) is "cannot be determined"
  (PREVENT-TAHA8 composite: 2.80 (1.45-5.37)).
- A common person-time across rows is an assumption we make from the table
  layout, so its failure is soft unless the paper states it.

## Retracted trials with published investigations (2026-12-07)

| Paper | Level | Outcome-level findings | Reporting errors | Tier B |
|---|---|---|---|---|
| Sato, folate + B12, JAMA 2005 | 2 | All-fracture risk table exceeds the hip-fracture risk table in the treatment arm at 12 months (299 > 298; checked on the page image). The paper states the same censoring for both analyses, so anyone at risk of a first fracture of any kind is at risk of a first hip fracture: impossible. Soft: 43 hip fractures per 1000 PY needs more person-time (>= 620 PY) than the risk table allows (<= 580 PY); 27/628 = 43.0 suggests n x 2 years was used | 0 | Table 1: categorical similarity p = 0.024 (4 of 8 binary variables have identical counts in both arms); continuous Carlisle not significant under max-p |
| Sato, risedronate, women with AD, Arch Intern Med 2005 | 1 | - | Abstract says 29 control patients (24 hip) with fractures, results say 27 (19 hip, site breakdown sums to 27) and then 29; the nonvertebral RR 0.28 (0.13-0.59) only reproduces with 29 | Continuous Carlisle similarity p = 0.037 (max-p) |
| Sato, risedronate, men after stroke, Arch Intern Med 2005 | 1 | - | "15 (80%)" and "15 (79%)" of 28 and 29 fallers; RR 0.19 vs crude 2/10 = 0.20 | - |
| Bezwoda, JCO 1995 | 1 | - | 54 of 45 patients with grade >2 haematological toxicity; CR 2/45 "95% CI 2% to 7%" (every binomial convention gives an upper limit of 10-16%); CR 23/45 CI matches no single convention; 4 wrong percentages | - |

What this round shows
- Only one of the four confirmed-misconduct trials reaches level 2, and only
  through a structural check (nested risk tables) added in this round. Our
  checks mostly see the reporting errors that fabricated papers also contain;
  the papers are internally consistent where it matters for the outcome
  (the risk tables of Sato JAMA account exactly for events and dropouts).
  This is the limit the handbook states: data fabricated first and analysed
  correctly afterwards cannot be caught from the summaries of one paper.
- What Bolland et al. used against Sato is aggregation across 33 trials of
  one group (baseline p-value distribution, implausible effect sizes,
  duplicated data). Per trial, the max-p Carlisle test has little power at
  1-decimal rounding: pooled over the three Sato trials here, p(too similar)
  = 0.55 under max-p. Identical printed means are not evidence once rounding
  is honoured. Author-level aggregation and between-trial checks (shared
  numbers across papers) are the missing layer.
- Bezwoda was exposed by an on-site audit; from the paper alone the signal
  is a cluster of arithmetic errors (8) plus an impossible confidence
  interval, i.e. level 1 under our rules. The rule that arithmetic errors
  alone cap at level 1 is deliberately conservative and is the main lever
  for calibration.

Code added in this round: nested-endpoint risk tables / events
(A.km.nested_risk_table, generalises PFS <= OS), person-time bounded by the
risk table (C/A.km.person_time_bound), binomial proportion CI union
(A.cons.prop_ci), exact conditional similarity test for binary baseline
variables (B.t1.categorical_similar, null-validated: 0% rejections at 5% in
2000 simulated trials, i.e. conservative).
