# Sieve

Sieve helps researchers decide which results in a published randomized trial deserve a second look. It works with the numbers a reader can see in the paper, including baseline tables, confidence intervals, event counts and the numbers at risk below a survival curve. It requires no individual patient records.

Consider a trial that reports 40 deaths and a hazard ratio of 0.75 with a 95% confidence interval of 0.60 to 0.94. The hazard ratio lies inside its interval. The harder question is whether 40 deaths could give a conventional Cox estimate that precise. Sieve checks the interval against the information available from the deaths and points the reviewer back to the relevant figure.

A researcher, a PDF extraction pipeline or an AI assistant can prepare the data. The Python scripts perform the calculations and assign a review priority. The reviewer then checks the original pages, analysis population and statistical methods before interpreting a finding.

**If you already extract data from PDFs**, start with [the JSON input guide](INPUT.md) and [a complete one-row example](examples/one_hr.json). You can use the Python tools directly without an AI assistant.

[Quick start](#quick-start) · [Statistical checks](#what-gets-checked) · [Example output](#example-output) · [Review levels](#how-papers-are-graded) · [Repository guide](#repository-guide)

## How Sieve evaluates a result

Sieve distinguishes three kinds of evidence. The distinction matters because a small probability, a violated bound and a transcription discrepancy call for different follow-up.

| Finding | What Sieve establishes | What to check in the paper |
| --- | --- | --- |
| Constraint violation | The reported quantities cannot all hold under the assumptions of the calculation. | Do the counts and interval come from the same analysis? Did the authors use a different variance estimator? |
| Statistical test | A pattern is unusual under a specified model of randomization, sampling or follow-up. | Could the study design explain the pattern? How many other comparisons were examined? |
| Consistency item | Two printed numbers disagree, or the reported calculation could not be reproduced. | Check the denominator, units, reference group and table footnotes. |

The [grading code](scripts/grading.py) assigns each finding a category. Use the `category` field in the output when processing results. The first letter of a check ID reflects older naming conventions and does not reliably identify its current role.

## What gets checked

### 1. Baseline characteristics

A randomized trial will generally have some differences between groups at enrollment. If almost every mean in Table 1 is unusually close to its counterpart, the pattern may be more informative than any single row.

For continuous measurements, Sieve uses the arm sizes, means and standard deviations to compare each row and to measure agreement across the table. The joint check uses the [Proschan–Shaw method](https://doi.org/10.1371/journal.pone.0239121), extended to several arms. It adds the squared contrast scores and examines the lower tail of the sum. The reference calculation assumes a common correlation of 0.75 between measurements. Other correlations and the earlier Stouffer calculation are shown for comparison only. The assumed correlation matters because several lab values measured on the same patients can move together.

For categorical characteristics in two arms, Sieve holds the category totals fixed and calculates how often random allocation would produce proportions at least this close. Variables used to balance treatment assignment should be marked in the input. Derived and repeated measurements should also be identified so that the joint test can exclude them.

### 2. Survival outcomes

A hazard ratio and its confidence interval give an estimate of precision. The event count limits how much precision is available. With a total of *D* events, the reference information bound is *D*/4. When the paper specifies a Cox model and provides both arm counts, Sieve uses the sharper bound $D_1D_0/(D_1+D_0)$.

Several other checks become possible as more of the figure is extracted.

- **Arm sizes and event counts** let Sieve simulate the ordering of events and censoring in eligible treatment-only analyses. It compares the reported interval with intervals obtained under administrative and random censoring, retaining the larger tail probability.
- **Subgroup estimates** let Sieve compare the spread of log hazard ratios with their reported uncertainty. Each comparison uses disjoint groups from one baseline characteristic, such as age. An overall estimate would reuse the same patients.
- **Numbers at risk and Kaplan–Meier estimates at matching times** help distinguish exits due to events from exits due to censoring. Sieve bounds the number censored and can compare censoring patterns between arms. A few reported landmarks can suffice. There is no need to digitize an entire curve.

### 3. Binary outcomes

For an outcome such as survival at 30 days, the useful entries are the number alive and the number assessed in each arm. They determine a crude odds ratio or risk ratio. Adjustment can change the point estimate, so Sieve skips crude reconstruction for an adjusted effect. When the authors specify an ordinary logistic model, the four cell counts still give a lower bound on the standard error of the log odds ratio.

If the report gives the same counts separately for two disjoint baseline subgroups, Sieve also checks how responses are distributed between them. Conditioning on the response totals removes the unknown common odds ratio. The resulting exact calculation can identify unusually similar subgroup results as well as heterogeneity.

### 4. Recurrent events

A table might report 327 falls among 186 patients, of whom 104 fell at least once. All three numbers matter. The total counts falls, while the last number counts people. The distinction is lost if both are exported as a generic event count.

Sieve checks whether the reported mean, standard deviation, maximum and number affected could come from one set of nonnegative integer counts. It also checks rate-ratio precision against the event totals. A separate test asks whether the events reached unusually many different patients. It allows individual Poisson rates to differ and requires only the number observed, the total events and the number affected. It does not apply when observation stops at the first event.

### 5. Consistency across tables and figures

Sieve recomputes percentages, checks that exhaustive subgroups add to the reported total, and compares event rates with person-time. It can also reproduce selected tests from the underlying table or group summaries. These checks often help locate a wrong denominator or a value copied from the wrong column. By themselves they can raise a paper only to Level 1.

## Example output

The [fictional survival example](examples/one_hr.json) contains the 40 deaths from the opening paragraph, split 18 and 22 between arms. The following is a condensed reading of its report.

| Item | Result |
| --- | --- |
| Overall survival | HR 0.75, 95% CI 0.60–0.94 |
| Information implied by the printed interval | 76.24 |
| Information after allowing for the widest compatible interval | 71.80 |
| Maximum under the stated Cox model | 18 × 22 / 40 = 9.90 |
| Finding | Strong constraint violation, `A.cox.information` |
| Review priority | Level 3 |

The report says **zero statistical tests** ran. That is expected. The event counts alone establish a bound, so this finding needs no p-value. A reviewer should first check whether the deaths and the interval refer to the same endpoint and cutoff.

## How papers are graded

The highest applicable level determines the paper's place in the review queue.

| Level | Trigger |
| --- | --- |
| 3 | A strong constraint violation or any test with p < 0.001 |
| 2 | A weak constraint violation or any test with 0.001 ≤ p < 0.01 |
| 1 | A consistency discrepancy or any test with 0.01 ≤ p < 0.05 |
| 0 | No finding raised the level. Check coverage because all relevant checks may have been skipped. |
| Unrated | No usable input section, an unchecked draft, uncertain transcription or an unresolved alternative reading |

The current program uses **individual test p-values without adjustment across the paper**. The Cox simulation and the censoring comparison both count as tests. A paper with many reported comparisons has more opportunities for a small p-value. Read `tests_run`, `tests_below_0.05` and the skipped checks alongside the level. The thresholds are provisional. A level measures review priority and cannot establish an error or misconduct.

## Quick start

Use Python 3.10 or later. Run these commands from the directory containing this README.

```sh
python -m pip install numpy
python scripts/validate_input.py examples/one_hr.json
python scripts/run_audit.py examples/one_hr.json --out demo.findings.json --report demo.md
```

Open `demo.md` to review the result above. The Markdown report shows up to 15 tests ordered by p-value. The JSON file contains the full findings, including assumptions and details for downstream analysis.

### Input for the Python scripts

Supply **one UTF-8 JSON object per paper**. Include `paper.id` and whichever sections the paper supports. A paper with Table 1 alone is a useful input. Keep counts as integers and printed decimals as strings so that `"0.60"` keeps both digits.

| PDF content | Destination in the extraction |
| --- | --- |
| Baseline characteristics | `baseline.variables[]` or several tables in `baselines[]` |
| Hazard ratios and forest plots | `endpoints[].hr_rows[]` |
| Kaplan–Meier landmarks and risk tables | `endpoints[].arms[]` |
| Binary effects and subgroup counts | `consistency.ratios[]` and `consistency.binary_partitions[]` |
| Repeated events and incidence rate ratios | `count_outcomes[]` |
| Percentages, totals, reported tests and rates | `consistency` |

The [input guide](INPUT.md) maps printed entries to fields and explains missing values, treatment order and method flags. The [multi-section example](examples/minimal.json) shows how the sections fit together. Raw page text and table coordinates need to be mapped to this format before auditing.

### Run a batch

```sh
python scripts/validate_input.py examples/
python scripts/run_audit.py examples/ --out results/
```

Replace `examples/` with your own input directory. Sieve reads the JSON files directly in that directory, skips `*.findings.json` and writes a report and findings file for each successful input. Start with `results/levels.csv`. Rows marked `error` identify files that failed processing. An `unrated` row means the file was processed but the program withheld a level.

### Working from a PDF

If you need page text or images, install the optional PDF tools.

```sh
python -m pip install pypdfium2 Pillow
python scripts/pdf_to_text.py paper.pdf --png
```

The output helps a reader or extraction tool locate the numbers. Use [SKILL.md](SKILL.md) for the AI-assisted workflow. Teams with their own PDF parser can skip this step.

## Repository guide

| Location | Purpose |
| --- | --- |
| [INPUT.md](INPUT.md), [schema](schema/extraction.schema.json), [examples](examples/) | Field definitions and runnable inputs for collaborators |
| [validate_input.py](scripts/validate_input.py), [run_audit.py](scripts/run_audit.py), [grading.py](scripts/grading.py) | Check the extraction, run the audit and assign review priority |
| [baseline_table_check.py](scripts/baseline_table_check.py) | Baseline arithmetic and balance |
| [cox_gap.py](scripts/cox_gap.py), [forest_local.py](scripts/forest_local.py), [censor_grid.py](scripts/censor_grid.py) | Survival precision, subgroup comparisons and censoring |
| [hr_checks.py](scripts/hr_checks.py), [km_checks.py](scripts/km_checks.py) | Additional checks on hazard ratios and survival summaries |
| [outcome_models.py](scripts/outcome_models.py), [count_outcome_check.py](scripts/count_outcome_check.py), [consistency_check.py](scripts/consistency_check.py) | Binary outcomes, repeated events and reconstruction of reported statistics |
| [tests/](tests/), [research/](research/), [references/](references/) | Regression cases, method development and background notes |

## Tests and research data

Run the regression suite with `python tests/run_tests.py`. The published examples and synthetic cases exercise different parts of the program. Their results alone cannot establish a false-positive rate for a new collection of trials.

For research on a larger sample, the following optional commands fetch open-access XML where available and summarize the checks by article and sample. Replace the email address with your contact address.

```sh
python scripts/fetch_samples.py --set control --n 300 --email you@example.org --no-pdf --out samples
python scripts/fetch_samples.py --set retracted --n 200 --email you@example.org --no-pdf --out samples
python scripts/calibrate.py --samples samples --out calibration
```

These commands are independent of the JSON audit workflow. Automatic XML extractions are drafts and need review before individual papers receive a priority level.
