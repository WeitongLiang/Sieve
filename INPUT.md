# Preparing trial data for Sieve

This guide is for teams that already extract text and tables from PDFs. Your parser can keep its own internal format. Add an export step that writes **one UTF-8 JSON object per paper**, with a stable `paper.id` and one or more sections below. A PDF, a list of text blocks or a spreadsheet serialized as JSON still needs this mapping. The audit runs entirely on the exported values.

Start with [one_hr.json](examples/one_hr.json). Then use [minimal.json](examples/minimal.json) to see several sections in a single paper. The [JSON Schema](schema/extraction.schema.json) describes the document structure. The Python validator checks selected fields and actually runs the available checks with small simulation budgets. Use both structure and coverage when testing an exporter.

## Map a printed result to JSON

Jump to [baseline tables](#1-baseline-tables), [survival outcomes](#2-survival-outcomes), [binary outcomes](#3-binary-outcomes), [repeated events](#4-repeated-events-and-rates), [other reported statistics](#5-percentages-partitions-and-reported-tests) or [validation](#validate-the-export-and-inspect-coverage).

Suppose a paper gives the following fictional entry in Figure 2A. The methods specify a Cox model.

| Endpoint | Deaths on treatment | Deaths on control | HR (95% CI) |
| --- | ---: | ---: | --- |
| Overall survival | 18 | 22 | 0.75 (0.60–0.94) |

Keep the estimate, limits and deaths together in one row. The program can check this result even if the figure omits the arm sizes.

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

The example deliberately contains an interval much too narrow for the number of deaths. Preserve that discrepancy. The exporter should reproduce what was printed, including conflicting values, and give the reviewer enough information to locate them.

## Conventions for every section

| Data in the paper | Encode as | Example |
| --- | --- | --- |
| Trial identifier | Stable string, preferably the same as the filename stem | `"id": "trial-012"` |
| Sample size, event count, number at risk | JSON integer, without thousands separators | `"n1": 4012` |
| Estimate, CI limit, percentage, mean, SD, p-value, rate or person-time | String with the printed decimal places | `"lo": "0.60"`, `"pct": "8.0"`, `"p": "<0.001"` |
| Confidence level | Number in percent, default 95 | `"level": 90` |
| Visit times, rate multiplier | Numbers in the chosen units | `"t": 12`, `"per": 100` |
| Method or design indicator | JSON boolean when applicable | `"stratified": true` |
| Location | A page, panel, row or supplement reference | `"source": "p. 7, Table 2, row 4"` |

Normalize decimal points and remove percent signs in numeric fields. Keep trailing zeros from the PDF **before** converting anything to floating point. If a value is absent, omit the field. Reserve zero for a reported zero. A blank cell, an unreadable count and a printed zero have different meanings. Keep nonnumeric text such as “not estimable” in your extraction notes rather than passing it to calculations expecting numbers. A survival median of `"NR"` is supported.

Use the treatment arm first and the comparator second. Check which group is in the numerator of each reported effect. If the paper uses the opposite direction, align the counts and labels with the reported contrast and keep that analysis separate. Never silently invert an estimate. Match endpoint, time window, analysis population and data cutoff before combining numbers from different pages. A safety denominator may differ from the number randomized.

Only set method flags when supported by the paper. If the method is missing, omit the field. Keep a source for each row or its parent table. Store the original page text and coordinates separately if useful for traceability.

## 1. Baseline tables

Use `baseline` for one table or `baselines` for several distinct tables. In the latter case give each table a `label`. Do not emit the same table in both places. All arrays follow the order in `arms`.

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

- A continuous row needs a mean and SD per arm. If the table explicitly gives standard errors, set `summary` to `"sem"` on the variable and place those values in `sd`. A known scale range goes in `bounds`, for example `[0, 100]`. Two or more eligible continuous rows allow the joint similarity test.
- For a median with a range use `type: "median"` and entries such as `{"median":"65","lo":"34","hi":"84"}` in `values`. Do not infer a mean and SD or label quartiles as extrema.
- A categorical variable uses one `levels` array. Set `complete: true` only when the categories exhaust the denominator. Use a variable-level `n` array for different categorical denominators. The two-arm balance test needs mutually exclusive counts.
- On a variable, mark allocation factors with `stratified: true` or `minimized: true`. Use `derived: true` or `duplicate_of: "Weight"` for redundant measurements in the joint test. On the table, `randomized: false`, `matched: true`, `clustered: true` or `minimized: true` disables ordinary balance tests.

## 2. Survival outcomes

Create a separate object in `endpoints[]` for each endpoint and analysis. Give it a unique `name`. Use `hr_rows` for estimates and `arms` for the underlying survival curves. Either part can be supplied on its own.

| Available result | Fields to export |
| --- | --- |
| Overall HR and CI | `partition: "Overall"`, `hr`, `lo`, `hi`, `level`, `label` and `source` |
| Event counts | `events_arm1` and `events_arm0` on the HR row, or `events_total` if only the total is published |
| Eligible censoring simulation | Add `n_arm1` and `n_arm0` to the same row. Use the patients included in that analysis. |
| Subgroup forest plot | Repeat the same `partition` for one characteristic, e.g. `"Age"`. Give each row a different `subgroup`, e.g. `"<65"` or `">=65"`. Keep the overall row separate. |
| Reported methods | `hr_model: "cox"`, `ci_method: "wald"`, `p_value`, `p_test`, `stratified`, `covariates`, `weighted`, `penalized` or `variance: "robust"` as appropriate |

For the sharper Cox bound, supply both event counts and a stated Cox model. With a total alone the program can still use the total-event bound. Stratification or covariate adjustment rules out the simple treatment-only simulation. Mark subgroups defined after treatment with `postbaseline: true`. Never put an odds ratio or an incidence rate ratio in `hr_rows`.

Here is a separate example of a risk table and two landmark survival estimates.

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

Align each risk count with its actual time column. Use one time unit across both arms, landmarks and medians. The key `S` is uppercase. Percent is the default. Set `scale: "proportion"` on the arm for values such as `"0.810"`. If cumulative censor counts are printed, add the aligned array `risk_table.censored`. Verify the meaning of numbers in parentheses before using them. Set `time_varying_group: true` for changing group membership. To compare nested endpoints, put `"contains": "OS"` on the broader endpoint only when it includes all deaths recorded in the endpoint named `OS` over the same observation period.

## 3. Binary outcomes

Binary effects go under `consistency.ratios[]`. In a row printed as **36/100 vs 24/100**, set `a=36`, `n1=100`, `b=24`, `n0=100`. The denominators include the patients who had the event. They are not the numbers without the event.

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

Use `"or"` for odds ratios and `"rr"` for risk ratios. For a crude effect leave `model` absent. Mark adjusted effects explicitly. The adjusted OR precision check needs a stated logistic model and four positive cells. The conditional subgroup test uses exactly two disjoint baseline strata and can accommodate zero cells. It does not require an overall OR. Use `overlapping: true` or `postbaseline: true` where applicable.

## 4. Repeated events and rates

For “104 of 186 patients had a total of 327 falls,” export all three integers. A patient with five falls contributes five to `total_events` and one to `n_any`.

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

- `n`, `total_events` and `n_any` support the test of how widely events are distributed. Use `count_type: "event_count"` for recurrent events. If the paper reports only patients with an event, leave the total absent.
- Add `mean`, `sd`, `median`, `max`, `n_zero` or `pct_any` when reported for the same counts. Keep annualized rates out of the raw mean field. Mark nonstandard summaries on the arm with `adjusted`, `annualized`, `capped` or `first_event` as appropriate.
- For rates on an arm use `person_time`, `rate` and `rate_per`. The rate ratio uses `estimate`, whereas a binary ratio uses `est`. Use `"poisson"` or `"negbin"` only for a stated model. The precision check assumes model-based variance and, for negative binomial regression, expected information.

## 5. Percentages, partitions and reported tests

These checks are useful even when an effect estimate is missing. Combine the arrays below with any binary results in **one** `consistency` object. Duplicate JSON keys may silently discard earlier rows.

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

In `tests[].table` each row contains events and **non-events**. This differs from the denominators used in `ratios`. For a two-by-two comparison with an unspecified test, `chi2` allows Pearson, continuity-corrected and Fisher calculations where applicable. Use `fisher` for a stated Fisher exact test. For a pooled `t` test supply `groups` with two objects containing `mean`, `sd` and `n`. Mark incomplete partitions `exhaustive: false`. For a standalone rate, `per` is the multiplier in the published units.

## Validate the export and inspect coverage

From the repository root, with NumPy installed, try the examples before switching to your input directory.

```sh
python scripts/validate_input.py examples/
python scripts/run_audit.py examples/ --out results/
```

1. Resolve every `ERROR`. The validator returns exit code 1 if a file fails. Warnings may indicate a lost trailing zero or an unstated model. Leave genuinely unavailable methods unspecified.
2. Compare the `ran` line with the data you exported. For example, `one_hr.json` should run `A.cox.information`. An accepted file can still contain misspelled or unused fields. A missing section may produce no entry at all. Check for the expected checks as well as explicit skips.
3. Review `results/levels.csv`, then compare a few reports with the original PDF. Verify arm direction, time units and denominators. Batch filenames come from the input filename stem. Use a flat directory with unique filenames and keep the outputs separate.
4. Expect `one_hr` to receive Level 3 with zero statistical tests. The multi-section `minimal` example should receive Level 0 with six tests. The missing subgroup model warning in that example is intentional.

The current runner ignores legacy sections such as `design`, `manual_review`, `rarity`, `supplement` and `expected`. Move usable numbers into the relevant sections above. The validator does not perform complete JSON Schema validation or verify the source PDF.

### Drafts and ambiguous readings

Mark an unchecked extraction with `"auto": true` or an uncertain field's containing object with `"uncertain": true`. Either flag anywhere in the document withholds the paper's level. The legacy value `"extraction": "auto_regex"` also marks a draft. Remove a flag only after resolving the underlying uncertainty.

If the paper supports two interpretations, save each as a complete file, keep the item labels identical and record the ambiguity on the primary object, for example `"ambiguous_readings": ["Table 2 denominator may refer to treated or randomized patients"]`. Run the comparison in single-file mode.

```sh
python scripts/run_audit.py primary.json --variants alternative.json --out reviewed.findings.json --report reviewed.md
```

The runner matches findings by check ID and item label. A flagged item must survive every reading. Matched p-values use the largest value across readings. Without variants, a nonempty `ambiguous_readings` leaves the paper unrated. A folder run processes each file separately, so keep alternatives outside the batch directory.
