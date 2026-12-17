# Preparing trial data for Sieve

Sieve reads **one UTF-8 JSON object per paper**. Give the paper a stable `paper.id` and include the results you can extract reliably. A single table or figure is enough to get started.

If you use a PDF parser, keep its internal format. Map the numbers to the fields below when you export them, and keep a page reference for each result.

See [one_hr.json](examples/one_hr.json) for one estimate and [minimal.json](examples/minimal.json) for several types of results. The [JSON Schema](schema/extraction.schema.json) describes the structure. The [validator](scripts/validate_input.py) checks selected fields and shows which checks can run.

## Map a printed result to JSON

Jump to [baseline tables](#1-baseline-tables), [survival outcomes](#2-survival-outcomes), [binary outcomes](#3-binary-outcomes), [repeated events](#4-repeated-events-and-rates), [other reported statistics](#5-percentages-partitions-and-reported-tests) or [validation](#validate-the-export-and-inspect-coverage).

In this fictional trial, Figure 2A reports overall survival and the methods section specifies a Cox model.

| Endpoint | Deaths on treatment | Deaths on control | HR (95% CI) |
| --- | ---: | ---: | --- |
| Overall survival | 18 | 22 | 0.75 (0.60–0.94) |

Put the hazard ratio (HR), confidence interval (CI) and death counts in the same row. These numbers are enough to check the precision of the HR even if the figure omits the arm sizes.

```json
{
  "paper": {
    "id": "demo-001",
    "citation": "Fictional two-arm trial for testing an extraction pipeline"
  },
  "endpoints": [
    {
      "name": "Overall survival",
      "hr_rows": [
        {
          "label": "OS, primary analysis",
          "partition": "Overall",
          "hr": "0.75",
          "lo": "0.60",
          "hi": "0.94",
          "level": 95,
          "events_arm1": 18,
          "events_arm0": 22,
          "hr_model": "cox",
          "source": "p. 5, Figure 2A and Methods, p. 3"
        }
      ]
    }
  ]
}
```

The interval in this example is too narrow for the reported number of deaths. **Keep the numbers as printed.** The `source` field lets the reviewer find both the figure and the description of the analysis.

## Conventions for every section

| Data in the paper | Encode as | Example |
| --- | --- | --- |
| Paper identifier | Stable string, ideally the filename without `.json` | `"id": "trial-012"` |
| Sample size, event count, number at risk | JSON integer, without thousands separators | `"n1": 4012` |
| Estimate, CI limit, percentage, mean, SD, p-value, rate or person-time | String with the printed decimal places | `"lo": "0.60"`, `"pct": "8.0"`, `"p": "<0.001"` |
| Confidence level | Number in percent, default 95 | `"level": 90` |
| Visit times, rate multiplier | Numbers in the chosen units | `"t": 12`, `"per": 100` |
| Method or design flag | JSON boolean when applicable | `"stratified": true` |
| Location | A page, panel, row or supplement reference | `"source": "p. 7, Table 2, row 4"` |

**Preserve precision.** Use a decimal point and remove the percent sign. Record `8.0%` as `"8.0"`. Capture trailing zeros before any conversion to floating point.

**Keep missing values distinct from zeros.** Omit an absent or unreadable value. Enter zero only when the paper reports zero. Keep text such as “not estimable” in your extraction notes. For a survival median that was not reached, Sieve accepts `"NR"`.

**Match the comparison.** Put treatment first and control second. If the paper reverses the contrast, keep that analysis separate and align the counts and labels with the printed estimate. Match endpoint, time window, population and cutoff across pages. Safety analyses may use fewer patients than were randomized.

**Record the method and source.** Set method flags only when the paper supports them. Give each row or its parent table a `source`. You can keep the original page text and coordinates separately.

## 1. Baseline tables

Use `baseline` for a single table. For several tables, use `baselines` and give each table a distinct `label`. Enter each table once. Keep the order of `arms` consistent across sample sizes, values, counts and percentages.

```json
{
  "paper": {"id": "baseline-demo"},
  "baseline": {
    "arms": ["Drug", "Control"],
    "n": [100, 110],
    "source": "Table 1",
    "variables": [
      {"name": "Age", "type": "continuous",
       "values": [{"mean": "62.4", "sd": "9.8"}, {"mean": "61.7", "sd": "10.3"}]},
      {"name": "Weight", "type": "continuous",
       "values": [{"mean": "71.2", "sd": "11.0", "n": 98},
                  {"mean": "72.0", "sd": "10.8", "n": 107}]},
      {"name": "Smoking", "type": "categorical", "complete": true,
       "levels": [
         {"level": "Current", "counts": [25, 22], "pcts": ["25.0", "20.0"]},
         {"level": "Other", "counts": [75, 88], "pcts": ["75.0", "80.0"]}
       ]}
    ]
  }
}
```

- **Means and SDs.** Give the mean and standard deviation (SD) per arm. Use `n` inside `values` for row-specific sample sizes, as in the weight row above. For standard errors, set `"summary": "sem"` on the variable and put the values in `sd`. Use `bounds` for a known scale range such as `[0, 100]`.
- **Medians and ranges.** Use `"type": "median"` with entries such as `{"median": "65", "lo": "34", "hi": "84"}` in `values`. Use the actual minimum and maximum for the range. Keep quartiles separate and leave unreported means and SDs out.
- **Categories.** Put all categories for one variable in a single `levels` array. Set `"complete": true` only if they cover the full denominator. If denominators vary by variable, add an `n` array to the variable. The two-arm balance check needs mutually exclusive categories.
- **Randomization.** Set `"stratified": true` or `"minimized": true` on variables used to balance assignment. Sieve skips the usual balance checks for tables marked `"randomized": false`, `"matched": true`, `"clustered": true` or `"minimized": true`.
- **Related measures.** The joint similarity test needs at least two eligible continuous variables. Mark redundant measures with `"derived": true` or `"duplicate_of": "Weight"`.

**Published p-values.** Put a two-sided p-value such as `"printed_p": "0.76"` on the variable. Set `p_test` on that row or give the table defaults with `"p_tests": {"continuous": "t", "categorical": "chi2"}`. A row setting overrides the default.

Use `"t"` for a pooled t-test with SDs, `"chi2"` for chi-square and `"fisher"` for Fisher's exact test on a 2 × 2 table. The [reported tests section](#5-percentages-partitions-and-reported-tests) explains the alternatives Sieve allows for `"chi2"`. Sieve skips baseline p-value checks when the method is missing or unsupported.

An explicit test in `consistency.tests` takes precedence if it has a p-value and a matching label. Use the variable name for one table or `<table label> / <variable name>` for several.

## 2. Survival outcomes

Create one entry in `endpoints[]` for each endpoint and analysis. Give it a unique `name`. Use `hr_rows` for hazard ratios and `arms` for survival curves. You can supply either or both.

| Result in the paper | Fields to export |
| --- | --- |
| Overall HR and CI | Set `"partition": "Overall"` and include `hr`, `lo`, `hi`, `level`, `label` and `source`. |
| Event counts | Put `events_arm1` and `events_arm0` on the HR row. Use `events_total` if the paper gives only the total. |
| Arm sizes | For the censoring simulation, add `n_arm1` and `n_arm0` to the same row. Use the numbers in that analysis. |
| Subgroup forest plot | Use one `partition` per characteristic, such as `"Age"`, and a distinct `subgroup` for each row, such as `"<65"` and `">=65"`. Keep the overall estimate separate. |
| Comparable HR intervals | Give each estimate a unique `label`. Identify the table with `table_id` or a shared `source`. Use `ci_group` for separate panels and `issue_id` for repeated estimates. See [review metadata](#review-metadata). |
| Analysis details | Record `"hr_model": "cox"`, `"ci_method": "wald"`, `p_value`, `p_test`, `stratified`, `covariates`, `weighted`, `penalized` or `"variance": "robust"` where applicable. |

Sieve can check HR precision with just the total event count. A stated Cox model and counts by arm give a tighter bound. The simulation requires an unadjusted, unstratified comparison. Mark subgroups defined after treatment with `"postbaseline": true`.

Reserve `hr_rows` for hazard ratios. Use [binary outcomes](#3-binary-outcomes) for odds and risk ratios and [repeated events](#4-repeated-events-and-rates) for incidence rate ratios.

The following example pairs a risk table with survival estimates at 12 and 24 months.

```json
{
  "paper": {"id": "km-demo"},
  "endpoints": [{
    "name": "Overall survival",
    "arms": [
      {"arm": "Drug", "n_randomized": 300, "events": 150,
       "risk_table": {"times": [0, 6, 12, 18, 24], "at_risk": [300, 268, 228, 180, 110]},
       "scale": "percent", "landmarks": [{"t": 12, "S": "81.0"}, {"t": 24, "S": "60.0"}],
       "median": {"value": "NR"}, "source": "Figure 2A, months"},
      {"arm": "Control", "n_randomized": 300, "events": 175,
       "risk_table": {"times": [0, 6, 12, 18, 24], "at_risk": [300, 259, 212, 160, 92]},
       "scale": "percent", "landmarks": [{"t": 12, "S": "75.3"}, {"t": 24, "S": "53.2"}],
       "median": {"value": "27.1", "lo": "24.0", "hi": "NR"}, "source": "Figure 2A, months"}
    ]
  }]
}
```

- **Time points.** Match each risk count to the time directly above it. Use one time unit for both arms, the survival estimates and the medians.
- **Survival estimates.** Use uppercase `S`. Sieve expects percentages by default. For proportions such as `"0.810"`, set `"scale": "proportion"` on the arm.
- **Censoring.** Align cumulative censoring counts in `risk_table.censored` with `times`. Check the legend before interpreting counts in parentheses. Set `"time_varying_group": true` if patients can change groups.
- **Nested endpoints.** If a broader endpoint includes every death in an endpoint named `OS` over the same observation period, set `"contains": "OS"` on the broader endpoint. The value must match the other endpoint's `name`.

## 3. Binary outcomes

Use `consistency.ratios[]` for binary effects. For **36/100 vs 24/100**, enter `a = 36`, `n1 = 100`, `b = 24` and `n0 = 100`. Both denominators include everyone assessed in that arm.

```json
{
  "paper": {"id": "response-demo"},
  "consistency": {
    "ratios": [
      {"label": "Response at week 12", "type": "or",
       "a": 36, "n1": 100, "b": 24, "n0": 100,
       "est": "1.78", "lo": "0.95", "hi": "3.35",
       "adjusted": true, "model": "logistic", "source": "Table 2"}
    ],
    "binary_partitions": [
      {"label": "Week 12 response by age", "source": "Figure 3",
       "strata": [
         {"label": "Under 65", "a": 20, "n1": 55, "b": 14, "n0": 60},
         {"label": "65 or older", "a": 16, "n1": 45, "b": 10, "n0": 40}
       ]}
    ]
  }
}
```

**Effect estimates.** Set `type` to `"or"` for an odds ratio or `"rr"` for a risk ratio. Leave `model` out for a crude comparison. Mark adjusted estimates with `"adjusted": true`. The precision check for an adjusted odds ratio requires a stated logistic model.

Enter counts and denominators for both arms when available. For logistic models with treatment coded 0/1, Sieve can work with both arm sizes even if one or both event counts are missing. It can also use `n_total` alone. Set `"model": "logistic"` and `"binary_predictor": true` only when both details are confirmed.

Record `"variance": "robust"` or flags such as `penalized`, `weighted`, `interaction` and `different_sample` when they apply.

**Subgroups.** Use one `binary_partitions` entry per baseline characteristic. Include at least two independent, mutually exclusive strata. Supply `a`, `n1`, `b` and `n0` for each, keeping arm order and follow-up fixed. Zero counts are valid. An overall odds ratio is optional.

Set `"overlapping": true` or `"postbaseline": true` on ineligible partitions. Sieve enumerates small sets of possible allocations and samples larger ones. The default is 3,999 draws. With `--mc 0`, Sieve runs only the exact subgroup comparisons.

**Rare events.** In `consistency.binary_rare[]`, use `p_min` for a minimum risk between 0 and 1, exclusive. Cite a prespecified external `reference` that supports this bound for every patient's follow-up. Without both fields, Sieve reports only a sensitivity analysis for zero events and skips positive counts.

```json
{
  "paper": {"id": "binary-limited-demo"},
  "consistency": {
    "ratios": [{"label": "Adjusted OR", "type": "or", "n_total": 600,
                "binary_predictor": true, "model": "logistic", "adjusted": true,
                "lo": "0.56", "hi": "1.22"}],
    "binary_rare": [{"label": "Zero events, sensitivity only", "n": 48, "events": 0}]
  }
}
```

## 4. Repeated events and rates

If 104 of 186 patients had a total of 327 falls, keep all three numbers. A patient who fell five times contributes five to `total_events` and one to `n_any`.

```json
{
  "paper": {"id": "falls-demo"},
  "count_outcomes": [{
    "name": "Falls over 12 months",
    "count_type": "event_count",
    "arms": [
      {"arm": "Intervention", "n": 186, "total_events": 327, "n_any": 104},
      {"arm": "Control", "n": 184, "total_events": 500, "n_any": 109}
    ],
    "rate_ratio": {"model": "negbin", "estimate": "0.67", "lo": "0.48", "hi": "0.94"},
    "source": "FAST, Table 2 and Results"
  }]
}
```

- **Event counts.** Set `"count_type": "event_count"` for recurrent events. Together, `n`, `total_events` and `n_any` show how widely the events were spread. If the paper reports only the number of patients affected, omit `total_events`.
- **Patient summaries.** Add `mean`, `sd`, `median`, `max`, `n_zero` or `pct_any` when they describe the same counts. Keep annualized rates out of `mean`. Record thresholds such as 40 patients with at least two events as `"at_least": [{"k": 2, "n": 40}]`.
- **Variation across patients.** Checks for a low SD or maximum need `n` and either a total or a mean. For a standard error of the mean, put it in `sd` and set `"sd_type": "se"`. Set `sd_divisor` to `"n-1"` or `"n"` if known. Otherwise Sieve allows either.
- **Rates.** Put `person_time`, `rate` and `rate_per` on the arm. For a rate ratio, use `rate_ratio.estimate`. A binary ratio uses `est` instead. By default, `arm1` and `arm0` refer to positions 0 and 1 in `arms`.
- **Model details.** Record the reported `model`, `variance`, `ci_method` and any `covariates` in `rate_ratio`. Use `"poisson"` or `"negbin"` only when stated. The precision check assumes model-based variance and, for negative binomial regression, expected information.

The three checks on event spread assume independent, uncapped counts. Flag `adjusted`, `annualized`, `capped` or `first_event` on the affected arm. Also record `informative_followup`, `event_dependent`, `clustered`, `weighted` or `imputed` when applicable.

## 5. Percentages, partitions and reported tests

You can check a table even when it gives no effect estimate. Put the arrays below and any binary results in **one `consistency` object**. Repeating a JSON key can silently replace earlier entries.

```json
{
  "paper": {"id": "table-demo"},
  "consistency": {
    "counts": [{"label": "Drug response", "num": 36, "den": 100, "pct": "36.0", "source": "Table 2"}],
    "partitions": [{
      "label": "Drug response by age", "overall": {"events": 36, "n": 100},
      "rows": [{"sub": "Under 65", "events": 20, "n": 55},
               {"sub": "65 or older", "events": 16, "n": 45}],
      "exhaustive": true, "source": "Figure 3"
    }],
    "tests": [{"label": "Response", "type": "chi2", "table": [[36, 64], [24, 76]],
               "p": "0.064", "source": "Table 2"}],
    "rates": [{"label": "Admissions", "events": 15, "person_time": "250.0",
               "rate": "6.0", "per": 100, "source": "Table 4"}]
  }
}
```

**Counts and totals.** For 36 events among 100 patients, `ratios` uses the total (`"a": 36, "n1": 100`). Each row in `tests[].table` uses events and **non-events** (`[36, 64]`). Mark incomplete partitions with `"exhaustive": false`. For standalone rates, `per` gives the multiplier in the published units.

**Tests from group summaries.** For a 2 × 2 table with an unspecified test, `"chi2"` allows Pearson's chi-square, a continuity correction or Fisher's exact test where applicable. Use `"fisher"` for a stated Fisher exact test. For a pooled t-test, set `"type": "t"` and supply two `groups` entries with `mean`, `sd` and `n`.

**Tests from a reported statistic.** Enter `stat` and `p` as printed strings. Include the degrees of freedom when the test needs them. If the paper gives a coefficient and its standard error, use the last row below instead of `stat`.

| Reported test | `type` | Fields alongside `p` |
| --- | --- | --- |
| Two-sided normal test | `"z"` | `stat` |
| Two-sided t-test | `"t"` | `stat`, `df` |
| Pearson correlation | `"r"` | `stat`, `df` equal to the sample size minus two |
| Upper-tail chi-square test | `"chi2"` | `stat`, `df` |
| Upper-tail F-test | `"f"` | `stat`, `df1`, `df2` |
| Two-sided normal Wald test | `"beta_se"` | `beta` and `se` as printed strings |

**Tests reported with a ratio.** For a hazard, odds, risk or incidence rate ratio, put `p_value` and `"p_test": "wald"` on the effect row only when the two-sided Wald test and log-Wald CI come from the same fit. Set `"multiplicity_adjusted": true` when applicable.

Keep bounds such as `"<0.001"` intact. If Sieve cannot reproduce a statistic from the supplied groups, it marks the associated p-value comparison as undecided. Record nonstandard methods explicitly and omit comparisons that require a model or degrees of freedom you cannot identify.

| Other array in `consistency` | Fields for one comparison |
| --- | --- |
| `pct_only` | `den` and `pct` when the numerator is unknown |
| `frequencies` | `n`, `counts` starting with the zero-event bin and optionally `n_any`. Confirm `"disjoint": true` and `"exhaustive": true`. |
| `cross_refs` | `values` keyed by at least two source locations. Use the same units and precision for the quantity being compared. |
| `prop_cis` | `x`, `n`, `lo` and `hi`. Optional fields are `level` and `unit` (default `"%"`, or `"proportion"`). |
| `pooled_moments` | `components` with `n`, `mean` and optional `sd`, plus `overall` with `mean` and optional `sd` |
| `subset_means` | `n`, `mean`, `n_subset`, `mean_subset` and optional `bounds` (default `[0, null]`) |
| `nnt` | `p1` and `p0` in percent and `nnt` as an integer |

### Review metadata

**Include all comparable rows, even when the numbers agree.** Sieve needs them to distinguish isolated errors from a pattern. Give each comparison a unique `label` within its table. Use `source` to locate each row and `table_id` to group rows with different source descriptions. Without an ID, Sieve uses the source text. A single baseline defaults to Table 1.

Use these optional fields on consistency rows, baseline variables, HR rows or count entries. Base them on the original result. A retraction notice alone cannot establish any of these flags.

| Field | How to use it |
| --- | --- |
| `issue_id` | Reuse one ID for repeated estimates, complementary rows or several discrepancies with the same cause. Without an ID, Sieve usually uses the item label. For 2 × 2 p-value comparisons, it uses cell counts and recognizes reversed categories. |
| `primary` | Set to `true` only if the discrepancy affects the prespecified primary outcome. |
| `verified` | Set to `true` after checking the original cells, analysis population, endpoint, method and rounding. |
| `impact`, `justification` | For a confirmed discrepancy, explain its effect and record `"material"` or `"severe"`. A severe conflict must affect a primary outcome to reach C3 on its own. |
| `independent_group` | Use distinct IDs for separately verified causes in independent sources. Omit this field if independence is uncertain. |

```json
{
  "paper": {"id": "consistency-demo"},
  "consistency": {
    "tests": [{"label": "Primary response", "type": "z", "stat": "0.52",
               "p": "<0.001", "source": "Table 2, row 1", "table_id": "T2",
               "primary": true, "verified": true}],
    "frequencies": [{"label": "Falls", "n": 30, "counts": [21, 5, 4], "n_any": 9,
                     "disjoint": true, "exhaustive": true, "source": "Table 3"}]
  }
}
```

In this fictional example, the frequency counts agree. The verified primary result receives C3 because the reported statistic of 0.52 cannot support the published p-value below 0.001.

**Count discrepancies.** A single count above its denominator or a frequency table that does not add up starts at C1. To raise it to C2 on the basis of its impact, verify the numbers and explain how the discrepancy affects the result. Set `"verified": true`, `"impact": "material"` and give the reason in `justification`.

**HR intervals.** Use `"ci_method": "wald"` only for a stated log-Wald interval. Sieve then checks log symmetry directly. If the method is unstated, omit `ci_method` or use `"unknown"` so Sieve can compare the row with similar intervals.

- Include every comparable row. Rows must share the endpoint, table or figure, confidence level, model and analysis settings. Without a `table_id` or `source`, Sieve cannot group the rows automatically.
- Sieve separates overall and subgroup estimates by default. Use a common `ci_group` such as `"adjusted-ITT"` for comparable rows in one panel. Use different groups for different populations, contrasts or adjustment sets. A shared label cannot override differences in endpoint, model or confidence level.
- A single asymmetric interval among at least five distinct, evaluable rows reaches C2 if the log HR differs from the midpoint of the log limits by at least 25% of the printed log half-width, even after allowing for rounding. Otherwise asymmetry alone stays at C1. The report shows the count and gap. Repeated asymmetry may reflect a common method and is exempt from the frequency rule.

**Systematic discrepancies.** C2 applies when at least three distinct errors affect at least 30% of comparable checks of one kind in a table. Continuous and categorical p-value checks form separate groups. Skipped and undecided rows stay out of the denominator.

The report shows both the raw number of C1, C2 and C3 rows and the distinct discrepancies in each group. Only Sieve's own tests contribute to the minimum audit p-value. See [how papers are graded](README.md#how-papers-are-graded) for the review levels.

## Validate the export and inspect coverage

With NumPy installed, run these commands from the repository root. Try the example files first, then replace `examples/` with your input folder.

```sh
python scripts/validate_input.py examples/
python scripts/run_audit.py examples/ --out results/
```

1. **Check the validator output.** Resolve each `ERROR`. The validator returns exit code 1 if any file fails. A warning can point to a lost trailing zero or an unstated model. Leave genuinely unknown methods unspecified.
2. **Read the `ran` line.** Check that the results you exported triggered the checks you expected. A valid file can still contain a misspelled or unused field. A missing section may produce no entry, even in the list of skipped checks.
3. **Compare the example results.** For `one_hr.json`, look for `A.cox.information` and Level 3 with zero statistical tests. For `minimal.json`, expect Level 0 with eight tests. The warning about a missing subgroup model is intentional.
4. **Review the batch.** Start with `results/levels.csv`. Compare a few reports with the original papers, paying particular attention to arm order, time units and denominators. Sieve names each output after its input file. Keep inputs in one folder with unique filenames and write results to a separate folder.

The validator checks selected fields and runs a small sample of simulations. It cannot verify the source PDF or guarantee full compliance with the JSON Schema. Sieve ignores the legacy sections `design`, `manual_review`, `rarity`, `supplement` and `expected`. Map any usable values to the sections above.

### Drafts and ambiguous readings

Mark an unchecked extraction with `"auto": true`. For an uncertain value, set `"uncertain": true` on the object that contains it. Either flag anywhere in the file leaves the whole paper unrated. Sieve also recognizes `"extraction": "auto_regex"` as a draft. Remove the flag once you have checked the source.

If the paper supports two readings, save each as a complete JSON file with identical item labels. Describe the ambiguity at the top level of the primary file, for instance `"ambiguous_readings": ["Table 2 denominator may refer to treated or randomized patients"]`. Compare the files in single-file mode.

```sh
python scripts/run_audit.py primary.json --variants alternative.json --out reviewed.findings.json --report reviewed.md
```

Sieve matches findings by check ID and item label. A finding must hold under every reading. Matched tests use the largest p-value across readings. Without variants, a nonempty `ambiguous_readings` leaves the paper unrated. Keep alternatives outside the batch folder so they are not counted as separate papers.
