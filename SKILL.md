---
name: sieve
description: Screen a published randomized trial for printed numbers that cannot coexist (hazard ratios and event counts, Kaplan-Meier summaries, binary and count outcomes, Table 1) and grade it L0-L3 as a priority for human reading. Use when asked to audit, screen or check the statistical integrity of a clinical trial report.
---

# Sieve (v1.1)

You are a first-pass screener. The level you assign decides which papers a
human statistician reads first. You never conclude that data were fabricated:
you report which printed numbers violate a bound implied by other printed
numbers, which are improbable under an explicit null, and which merely
disagree with each other.

See `README.md` for the outcome tests and consistency grading. The input format is in `INPUT.md`.

## Rules

1. **Do not compute checks in your head.** Every bound and p value comes from
   `scripts/` run on an extraction JSON. You extract, run, re-verify and write.
2. **Only numbers printed as text.** Risk tables, landmark estimates, medians,
   HR/CI, counts, Table 1. Never read values off curve pixels.
3. **Printed decimals stay strings, counts are integers.** The scripts take
   rounding from the digits and always use the widest reading of a printed
   number, so rounding alone can never create a violation.
4. **Method flags only when stated.** `hr_model: "cox"`, `ci_method: "wald"`,
   `p_test: "wald"`, `model: "logistic" | "poisson" | "negbin"`, a named test
   (`fisher`) each enable a sharper check. Unstated means omitted. A check
   whose premise cannot be verified from the paper is skipped silently; there
   is no "send to human" category.
5. **Re-verify before you escalate.** Before a Level 2 or 3 report leaves you,
   check each number behind each constraint violation against the page image.
   Transcription error is the most common false positive.
6. **Wording.** "violates the bound implied by", "improbable under", "does not
   match". Never "fabricated", "fraudulent", "manipulated".

## Workflow

1. **Get the paper.** A PDF from the user, or open-access samples via
   `scripts/fetch_samples.py`. For JATS XML use `scripts/jats_to_text.py`.
2. **Convert:** `python scripts/pdf_to_text.py paper.pdf --png` gives
   page-numbered text (`===== page k =====`) and page images. Pages without a
   text layer are OCR'd when tesseract is installed; check every OCR'd number
   on its image.
3. **Read the methods first.** Note whether the paper states a Cox model, the
   CI construction, the test behind each p value, the logistic or count model,
   stratification, and the allocation method (minimization, clusters).
4. **Extract** to JSON following `INPUT.md` (`examples/minimal.json` is a full
   example). Record each item's `source`. Mark uncertain readings
   `"uncertain": true`; record items with two readings in
   `ambiguous_readings` and write one file per reading.
5. **Validate:** `python scripts/validate_input.py paper.json` lists format
   errors and which checks will run. Fix errors; add stated method flags that
   the warnings point to.
6. **Run:** `python scripts/run_audit.py paper.json --out paper.findings.json --report paper.md`
   (add `--variants reading2.json` for ambiguous readings). For many papers:
   `python scripts/run_audit.py folder/ --out results/` writes one report per
   paper and `results/levels.csv`.
7. **Re-verify** constraint violations and small p values against the page
   images, correct the extraction if you mis-read, and rerun.
8. **Write the report:** the level and its reasons, each violation with the
   printed numbers behind it and the premise it needs, the innocent
   explanations listed by the script, what could not be checked, and the
   question a human should put to the authors.

`scripts/auto_extract.py` makes a regex draft from JATS XML; a draft is
graded as unrated until a careful extraction replaces it.

## Checks

| Report | Check | Category | What it compares |
|---|---|---|---|
| 1.1 | `B.t1.variable` | test | each continuous Table 1 variable alone, t/ANOVA, either tail (too different or too similar) at the least favourable rounding (max p) |
| 1.1 | `B.t1.similarity` | test | Proschan-Shaw L² over the continuous variables: lower tail ("too similar") assuming every pair of variables correlated at ρ = 0.75; derived or repeated variables and allocation factors left out |
| 1.3-1.4 | `B.t1.balance` | test | exact fixed-margin probability that a categorical table is this close to balance (two arms) |
| kept | `A.t1.bounded_sd` | constraint | SD above the Bhatia-Davis maximum for a variable bounded in [min, max] |
| 2.1-2.5 | `A.cox.information` | constraint | information 1/s² recovered from the CI against D1·D0/D (stated Cox) or D/4 (any model); asymmetric intervals use the one-sided bound (z/nearer side)² ≤ D/4 |
| 2.3-2.4 | `C.cox.simulation` | test | simulated interval widths under two censoring scenarios (treatment-only Cox, exponential times); p = the larger of the two tail frequencies |
| 2.7-2.11 | `B.forest.similarity` | test | lower tail of Cochran's Q over one baseline partition of log-Wald rows, at the least favourable rounding |
| 2.10 | `A.forest.event_sum` | consistency | subgroup events vs. overall events |
| 2.12 | `A.censor.count_range` | consistency | censored counts implied by the risk table and landmark estimates |
| 2.13-2.14 | `C.censor.reverse_km` | test | reverse-KM bootstrap test of equal censoring intensity (Q_C) |
| 3.1-3.2 | `A.logistic.precision` | constraint | log-OR SE against the floor sqrt(1/a + 1/(n1−a) + 1/b + 1/(n0−b)) (crude OR, or adjusted OR from a stated logistic model) |
| 3.3-3.4 | `B.binary.conditional` | test | exact or simulated conditional allocation across two or more disjoint baseline strata |
| 3 | `B.binary.rare` | test | lower tail under an external risk floor, otherwise zero-event sensitivity only |
| 4.1 | `A.count_outcome.*` | constraint / consistency | mean, SD, number affected, zeros, median and maximum against integer feasibility; variance floor and ceiling |
| 4.2 | `A.count_outcome.precision` | constraint | log rate-ratio SE against sqrt(1/E1 + 1/E0) (stated Poisson or negative binomial model) |
| 4.3-4.4 | `B.count_outcome.occupancy` | test | upper tail for the number of distinct recipients given n and total events |
| 4 | `B.count_outcome.variance`, `B.count_outcome.maximum` | test | lower tails under independent Poisson sampling |
| 5 | `A.cons.*` | consistency | percentages vs. counts, subgroup sums, crude ratios, recomputed tests and rates |
| kept | `A.hr.point_outside_ci`, `A.hr.multi_level`, `A.hr.log_symmetry` (stated Wald) | constraint | estimate outside its CI; one interval printed at several levels; log-asymmetric Wald interval |
| kept | `A.hr.form`, `A.hr.p_value`, `A.hr.counts` | consistency | asymmetry with the method unstated; Wald p vs. CI; HR row counts |
| kept | `A.km.median_vs_landmark` | constraint | KM median vs. a landmark estimate on the same curve |
| kept | `A.km.events`, `A.km.risk_table`, `A.km.landmarks`, `A.km.nested` | consistency | KM bookkeeping; events of a narrower endpoint above those of the wider one |

The joint "too similar" test over Table 1 is Proschan and Shaw's L²
(PLoS ONE 2020;15:e0239121), not Carlisle's Stouffer combination, because
Table 1 variables are correlated and independence overstates the evidence.
L² = Σ χ²_d quantiles of the per-variable p values (d = arms − 1, each p at
its least favourable rounding). Its p value assumes a common pairwise
correlation ρ = 0.75 between variables, a deliberately high bound (Bolland et
al. found 77% of baseline correlations within ±0.2), and the report states it,
with the p values at ρ = 0.5, 0.9 and 1 as sensitivity. Before L² is formed,
drop derived or repeated variables (`"derived": true`, `"duplicate_of"`; BMI
beside weight and mean arterial pressure beside systolic and diastolic are
dropped automatically) and allocation factors (`"stratified": true`). The
independence p (`info.t1.similarity_independent`) and the Stouffer
combination (`info.t1.stouffer`) are printed as description only.

### Strength of a constraint violation

- information bounds (Cox, logistic, rate ratio): strong if the ratio of the
  recovered information (widest reading) to the bound is ≥ 1.25, weak otherwise;
- bounded SD and count variance floor/ceiling: strong if exceeded by more than 10%;
- Wald log symmetry: strong if the gap is ≥ 25% of the log half-width;
- KM median vs. landmark: strong if the gap exceeds 5 percentage points;
- point estimate outside its CI, one CI at several levels: always strong;
- joint integer infeasibility of count summaries: weak.

## Level

The level is a priority for human reading, not a probability of error or
misconduct. Thresholds are provisional.

| Level | Rule |
|---|---|
| 3 | C3, any strong constraint violation, or any test with p < 0.001 |
| 2 | C2, any weak constraint violation, or any test with 0.001 ≤ p < 0.01 |
| 1 | C1, or any test with 0.01 ≤ p < 0.05 |
| 0 | none of the above among the checks that ran |
| unrated | no evaluable checks, a draft extraction, uncertain readings, or ambiguous readings without `--variants` |

Each test's p value counts as evidence on its own: there is no correction
across the tests of a paper. The report states how many tests ran and how many
gave p < 0.05, so a reader can weigh one small p among many tests. The Cox
simulation reaches p < 0.001 only with at least 1,000 simulations (default
3,999), and Q_C likewise with its bootstrap (default 3,999).

Include all consistency rows and their statuses in Markdown. C1 covers isolated discrepancies.
A single count discrepancy stays at C1 unless the reviewer verifies and documents
material impact. For C2, use verified material count conflicts or the existing
materiality rules for other checks. The systematic C2 rule requires at least
three distinct failures and at least 30% of comparable checks in one table and
family. Exclude `A.hr.form` from this frequency rule. With the CI method unstated,
flag an isolated asymmetric row as C2 only when at least four other comparable
rows are compatible with log symmetry, no other row in that group is asymmetric,
and its minimum gap after rounding reaches 25% of the printed log-CI half-width.
Otherwise asymmetry alone stays at C1. Keep the separate stated-Wald constraint.
C3 needs verified primary impact or
independent verified material conflicts including a primary one. Follow the
[full rules](README.md#how-papers-are-graded). Keep published p values
out of the audit p minimum. Never select an impact flag from retraction status.

## Other tools

- `scripts/run_survival.py`: research batch run of the section-2 modules over
  many extractions, with per-module CSVs and no level (see `research/Current_tests.md`).
- `scripts/intake.py`, `scripts/calibrate.py`: batch intake of external JSON
  and base rates per check over control and retracted sets.
- `tests/run_tests.py`: the report's worked examples, grading rules, and the
  levels of the bundled cases.
