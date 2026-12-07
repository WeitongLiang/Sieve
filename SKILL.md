---
name: outcome-audit
description: Screen a published clinical trial for internal inconsistencies in its survival outcomes (HR/CI, Kaplan-Meier summaries, event counts), count outcomes (exacerbations, seizures, rates), baseline table, design/SAP and supplement, and assign a risk level for human review. Use when asked to audit, screen or check the statistical integrity of a biomedical paper with time-to-event or count outcomes.
---

# Outcome audit (v0.4)

You are a first-pass screener. Your output decides which papers a human
statistician reads first. You never conclude that data were fabricated: you
report which printed numbers cannot coexist under the stated analysis, which are
improbable under an explicit null, and which merely look unusual.

## Non-negotiable rules

1. **Do not compute checks in your head.** Every Tier-A and Tier-B number comes
   from `scripts/` run on an extraction JSON. You extract, choose applicable
   checks, run scripts, interpret and grade.
2. **Never read numbers off curve pixels.** Use only numbers printed as text:
   risk tables, landmark estimates, medians, HR/CI, counts. Curve *shape*
   observations are Tier C only (references/km_shape_review.md).
3. **Record the CI level and method exactly** (95%, 97.38%, 99.67%; Wald,
   profile likelihood, unknown). A wrong level manufactures false failures.
4. **Re-verify before you escalate.** Any Tier-A failure must be re-checked
   against the page image before it enters the report; transcription error is
   the most common false positive.
5. **Nothing ever "passes".** Tier-A verdicts are *infeasible*, *not excluded*
   or *cannot be determined*; always report coverage.
6. **No false conviction.** A check may only enlarge the set of data sets it
   considers (wider rounding cells, union over conventions), never shrink it
   by plugging in a point value. When a printed item has several readings
   (events over the whole study vs. in the table window; days vs. months;
   ITT vs. treated; lower vs. averaged median), record every reading you
   cannot rule out (see "ambiguous readings" in the schema) - the scripts take
   the union.
7. **State the premise.** Every infeasibility carries a premise: `none` (holds
   under every standard convention), `stated` (needs a convention the paper
   states, e.g. "Wald CI", "Poisson regression", "Kaplan-Meier with
   Greenwood"), or `inferred` (needs a convention you or the script inferred).
   Inferred-premise findings are reported but graded below Tier 1.
8. Wording: "incompatible with [stated convention]", "improbable under [null]",
   "unusual". Never "fabricated", "fraudulent", "manipulated".

## Workflow

1. **Inventory** the paper: endpoints with HRs, forest plots, KM figures with
   risk tables, Table 1, design/statistical-analysis paragraph, supplement,
   the statistical method proposal (SMP; also called statistical analysis
   plan, SAP) and protocol if available, registry ID.
   **Read the SMP/SAP first**: it usually states the Cox model (stratified or
   not), tie handling, CI method (Wald vs profile likelihood) and alpha
   spending. Copy these into every hr_row (`ci_method`, `ties`, `stratified`)
   and into `design[].smp.planned`; what the paper says it actually did goes
   into `design[].smp.reported`. A stated CI method upgrades Wald-only
   failures from Tier C to Tier A. Also record what test produced each p
   (`p_test`: "wald", "lr", "log-rank", "score"), the KM variance and
   estimator for landmark CIs (`estimator`: "km" / "cif" / "nelson_aalen";
   `variance`: "greenwood" / "peto" / "aalen"), and, for count outcomes, the
   rate-ratio model (`poisson`, `negbin`, `quasipoisson`), covariates and
   whether SEs are robust. "unknown" is a valid answer and is handled
   conservatively; a guess is not.
2. **Extract** into `schema/extraction.schema.json` format. For JATS XML,
   `scripts/jats_to_text.py` renders text, tables and figure captions (with
   image file names) for reading. Also record: eligibility ranges of
   continuous baseline variables (`bounds`, e.g. age 18-65); enrolment start
   and end, data cut-off and follow-up claims (`design[].timeline`);
   incidence rates with person-time (`consistency.rates`); every reported
   test statistic with its table or summary data (`consistency.tests`);
   every count outcome (number of exacerbations, seizures, admissions, falls
   ...) per arm with n, total events, mean, SD (or SE), median, maximum, % with
   zero / >=1 / >=k events, person-time, rate and rate unit
   (`count_outcomes`); safety / incidence tables "rate per 100 PY (95% CI)"
   as `{"kind": "rate_table", ...}` with `pt_group` for rows counted over the
   same exposure; tables of events, rates and rate differences as
   `{"kind": "rate_difference", ...}` (see tests/cases/careful/control_PMC13639811.json
   and control_PMC13653501.json).
   (A regex draft
   from JATS XML is available: `scripts/auto_extract.py`; treat it as a
   draft only) (see the examples in
   `tests/cases/`). Keep numbers as printed strings ("0.60", not 0.6) so the
   rounding precision survives. Give every row a `source` (page/figure/table).
   Mark uncertain transcriptions with `"uncertain": true` and a note.
3. **Run** `python scripts/run_audit.py extraction.json --out findings.json --report report.md`.
4. **Manual-review modules** (no script yet, checklist-driven; put results in
   `manual_review` of the extraction and rerun):
   - `references/derivation_review.md` (appendix derivations, formulas)
   - `references/supplement_protocol_review.md` (supplement, SMP/SAP, protocol, registry)
   - `references/km_shape_review.md` (curve appearance, Tier C)
5. **Re-verify** each Tier-A failure on the page image; correct the extraction
   if you mis-read, rerun. Before a Level 2-3 report leaves your hands, list
   the extracted values behind each infeasible finding so a human can confirm
   them against the paper (the verdict is only as good as the extraction).
6. **Write the report**: risk level, the findings table, the assumptions each
   Tier-A failure depends on, the most plausible innocent explanations, coverage,
   and the specific question a human should ask the authors.

## Calibration mode (building the thresholds)

`scripts/fetch_samples.py` downloads open-access control trials, retracted
trials and the Zenodo confirmed-error register into `../samples/`;
`scripts/calibrate.py` audits each article (careful `extraction.json` if
present, otherwise the regex draft) and writes base rates per check and set
to `../calibration/`. Thresholds in `run_audit.grade` are to be set from
these tables, not from intuition. Auto-extracted findings must be inspected
(`findings.jsonl` keeps the text context) before a rate is trusted.

## Evidence tiers and verdicts

| Tier | Verdicts | Meaning | Examples (script) |
|---|---|---|---|
| A (T1 / T1c / T1c-inferred) | infeasible / not_excluded / cannot_determine | No integer or unrounded data set reproduces the printed numbers under the conventions named in the premise | HR/CI symmetry, information-bound width, LR width, p floor (`hr_ci_check`); risk-table accounting, censoring bounds, median vs landmark, Greenwood floor (`km_summary_check`); mean vs affected %, exact variance floor/ceiling, median vs zeros, joint (E,K,M) feasibility, rate x person-time, Poisson precision floor (`count_outcome_check`); % vs count, sums (`consistency_check`) |
| B (T3) | implausible / not_excluded | p value under an explicit null, computed with the **maximum-p rule**: the largest p over all unrounded values consistent with the print (valid at level alpha whatever the true values) | subgroup under-dispersion, Carlisle Table-1 test (each tail with its least favourable per-variable p), count under-dispersion vs iid Poisson, rare counts, p = 1.0000 |
| C (soft) | flag / not_excluded | Unusual, no calibrated null; raises priority only | Wald-only failures when the CI method is unknown, Greenwood floor when the estimator is not stated, design-vs-results mismatch, curve shape, manual review |

Premises (A only): **T1** = premise `none`; **T1c** = premise `stated` (the
paper states the convention); **T1c-inferred** = premise `inferred`.
Floating-point verdicts within 1e-9 of the boundary become *cannot_determine*;
integer/rational checks (counts, GRIM, variance floors, rates) are exact.

**Method-unknown rule:** when the CI construction is not stated, a row is Tier A
(premise none) only if it fails under *every* plausible construction (Wald and
LR). A Wald-only failure is Tier C (`C.hr_ci.method_dependent`); an LR-only
failure just means the interval is Wald (info). When the CI is symmetric on the
log scale AND the printed p equals the Wald p implied by that CI, the script
infers Wald: the Wald failures stay Tier A but with premise `inferred`
(T1c-inferred). A p value below even the LR floor rests on the premise "not a
score/log-rank test" unless `p_test` is stated. When a paper prints HR and p
but no CI, `A.hr_ci.p_floor` checks that p is not smaller than the information
bound allows.

**Count outcomes** (`count_outcome_check`, handbook Part II): integers make
counts unusually checkable. With n, mean (or total), SD, % zero (or >=1), median
and maximum the script enumerates every integer (total, number affected,
maximum) consistent with the print and asks whether any of them reproduces
each summary and all of them together. A rate-ratio CI narrower than
2z sqrt(1/E1 + 1/E0) is infeasible for a model-based Poisson fit (covariates
cannot reduce the variance) - T1c only when the model is stated.
Under-dispersion (variance < mean) is only T3: it contradicts the Poisson /
negative-binomial model class, not arithmetic, and only for genuine event counts
(`count_type: "event_count"`), not scores or days.

Extraction of risk tables: record the cumulative censored counts printed in
brackets, e.g. "129 (24) 85 (35)", as `risk_table.censored`; they make the
event and landmark checks exact. Record 2x2 effect sizes (RR / OR with CI) as
`consistency.ratios`. Example: NIAGARA subgroup
forest-plot CIs are asymmetric (probably profile likelihood) and would be false
positives under a Wald-only rule.

## Risk levels (PROVISIONAL - not calibrated)

The level is a *priority for human review*, not a probability of misconduct.
Honest reporting errors (typos, wrong denominators) are common in genuine
papers and are kept on a separate axis that cannot by itself raise a paper
above Level 1. Every report shows these axes:

- reporting_errors: arithmetic / typo-like Tier-A failures (A.cons, A.t1)
- outcome_incompatible_items: distinct items infeasible at outcome level with
  premise none/stated (A.hr_ci, A.km, A.rt_info, A.design, A.count_outcome)
- inferred_premise_items: items infeasible only under an inferred premise
- rarity_bonferroni_p: Bonferroni over Tier-B (max-p) p values
- soft_flag_items: items with Tier-C flags
- cannot_determine: verdicts too close to the boundary to issue

Provisional mapping (run_audit.grade; to be replaced after calibrate.py has
been run on control, retracted and confirmed-error corpora):
- **Level 3**: >=2 outcome-incompatible items; or 1 plus rarity p < 1e-4;
  or 1 plus soft / inferred-premise signals on >=2 other items.
- **Level 2**: 1 outcome-incompatible item; or rarity p < 1e-3; or >=1
  inferred-premise item.
- **Level 1**: reporting errors (any number) and/or soft flags only.
- **Level 0**: nothing found infeasible or implausible; state coverage.

Combine Tier-B p values only with Bonferroni (patients are shared across tests).
Never feed a Tier-A failure into a p-value combination.

## Module status

| Area | Module | Status |
|---|---|---|
| Reported HR and CI | `scripts/hr_ci_check.py` | implemented; reproduces memo examples |
| KM summaries (risk table, landmarks, medians) | `scripts/km_summary_check.py` | implemented; landmark vs total events (v0.3); Greenwood floor on landmark CIs, union over plain/log/log-log (v0.4) |
| Count outcomes (rates, exacerbations, seizures) | `scripts/count_outcome_check.py` | v0.4: exact integer checks C-B1..B4 + joint (E,K,M) programme, rates (C-B6), crude RR identity, Poisson precision floor (C-B7), under-dispersion T3 with max-p; brute-force validated. Rate tables (rate + Poisson CI per 100 PY: infers E and person-time, common person-time per arm) and Poisson rate differences; tested on 3 real controls |
| Risk-table information bound (memo s.8) | `scripts/risk_table_info_bound.py` | implemented (dual certificate); simulation-validated; unstratified HRs only |
| Counts / percentages / subgroup sums / rates / test statistics | `scripts/consistency_check.py` | implemented (rates and statcheck-style recomputation added v0.3) |
| Table 1 baseline | `scripts/baseline_table_check.py` | arithmetic + continuous Carlisle (exact F, rounding-aware) + categorical too-different tail; null-validated; eligibility-range SD checks (Bhatia-Davis, Tier A; log-concave, Tier C) |
| Subgroup homogeneity, rare counts | `scripts/rarity_tests.py` | implemented; subgroup test uses max-p over HR/CI rounding (v0.4) |
| Design / SMP (SAP) / protocol / registry | `scripts/design_check.py` + `references/supplement_protocol_review.md` | Schoenfeld, interim trigger, boundary, alpha-spending fraction (first look), SMP planned-vs-reported, endpoint switch, calendar timeline of follow-up |
| Appendix derivations | `references/derivation_review.md` | checklist only |
| Curve appearance | `references/km_shape_review.md` | checklist only (Tier C) |
| Sample corpus / calibration | `scripts/fetch_samples.py`, `scripts/auto_extract.py`, `scripts/calibrate.py` | implemented |

See `references/roadmap.md` for the planned tests per module.
