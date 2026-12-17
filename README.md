# Sieve

Sieve helps researchers decide which results in a published randomized trial deserve a closer look. It uses the numbers in the paper, including baseline summaries, confidence intervals, event counts and the numbers at risk below survival curves. No individual patient records are needed.

Suppose a trial reports 40 deaths and a hazard ratio of 0.75 with a 95% confidence interval of 0.60 to 0.94. The estimate falls inside the interval. Yet 40 deaths cannot support such a narrow interval in a conventional Cox analysis. Sieve flags the result and shows the calculation so you can trace it back to the paper.

You can enter the numbers by hand, export them from a PDF parser or use an AI assistant. The Python scripts run the checks and assign a review priority. If you already extract tables from PDFs, start with the [JSON input guide](INPUT.md) and the [single-result example](examples/one_hr.json).

[Quick start](#quick-start) · [Statistical checks](#what-gets-checked) · [Example output](#example-output) · [Review levels](#how-papers-are-graded) · [Repository guide](#repository-guide)

## How Sieve evaluates a result

Each type of finding points to a different part of the paper to review.

| Finding | What it means | Where to look first |
| --- | --- | --- |
| Constraint violation | The numbers cannot all be correct under the assumptions of the analysis. | Check that the counts and interval refer to the same patients and that the authors used the assumed method. |
| Statistical test | The observed pattern is unusual under a particular model of randomization, sampling or follow-up. | Review the study design and the number of comparisons examined. |
| Consistency item | Two entries disagree, or a calculation cannot be reproduced from the reported numbers. | Check the denominator, units, reference group and table footnotes. |

When working with JSON output, read the `category` field assigned by the [grading code](scripts/grading.py). The check ID alone can be misleading.

## What gets checked

| Area | What Sieve looks for |
| --- | --- |
| Baseline characteristics | Unusually similar groups, large differences in means, and means or standard deviations incompatible with the reported ranges |
| Survival outcomes | Hazard ratios that appear too precise for the event counts, unusually similar subgroup estimates, conflicts between survival curves and risk tables, and differences in censoring |
| Binary outcomes | Odds ratios that appear too precise, unusually small or large differences across subgroups, and too few events given a prespecified minimum risk |
| Repeated events | Incompatible event totals and patient counts, rate ratios that appear too precise, and events spread unusually evenly across patients |
| Reporting consistency | Percentages, totals, rates, effect estimates, confidence intervals and p-values that cannot be reproduced, or values that differ across the text, tables and figures |

The Markdown report lists all consistency checks, including passes, skips and undecided results. Sieve checks published p-values for agreement but counts only its own tests when reporting the smallest audit p-value.

## Example output

In the [fictional trial above](examples/one_hr.json), 18 patients died in one arm and 22 in the other. The report compares the information implied by the interval with the maximum those deaths could provide.

| Item | Result |
| --- | --- |
| Overall survival | HR 0.75, 95% CI 0.60–0.94 |
| Information implied by the printed interval | 76.24 |
| Information implied by the widest interval consistent with rounding | 71.80 |
| Maximum information under the stated Cox model | 18 × 22 / 40 = 9.90 |
| Finding | Strong constraint violation, `A.cox.information` |
| Review priority | Level 3 |

Even after allowing for rounding, the interval implies more than seven times the available information. The report shows **zero statistical tests** because this comparison uses a mathematical bound and needs no p-value. The first step is to verify the endpoint, analysis population and follow-up cutoff.

## How papers are graded

The highest applicable level sets the paper's review priority. The thresholds are provisional. A high level alone cannot establish an error or misconduct.

| Level | When it applies |
| --- | --- |
| 3 | C3, a strong constraint violation or an audit p-value below 0.001 |
| 2 | C2, a weak constraint violation or an audit p-value in the range 0.001 ≤ p < 0.01 |
| 1 | C1 or an audit p-value in the range 0.01 ≤ p < 0.05 |
| 0 | At least one check ran and none raised a concern |
| Unrated | No check could run, the extraction still needs review or an ambiguity remains unresolved |

**Consistency grades.** An isolated count discrepancy starts at C1, even if the numerator exceeds the denominator. C2 covers verified discrepancies that affect the result, clear reversals of statistical significance at 0.05 and systematic errors. A pattern is systematic if at least three distinct errors affect at least 30% of comparable checks of one kind in a table.

C3 applies to a verified severe conflict on a primary outcome. It also applies to independent, verified material conflicts in separate tables when at least one affects a primary outcome.

**Hazard ratio intervals.** A log-Wald interval must be symmetric on the log scale. If the paper leaves the method unspecified, repeated asymmetry may reflect the authors' choice of method and stays at C1. One clear exception among at least five comparable intervals can reach C2. The [input guide](INPUT.md#review-metadata) gives the cutoff and explains how to group rows.

**Statistical tests.** Sieve reports individual p-values without adjusting for multiple tests. More tests mean more opportunities to see a small p-value. Read the level alongside `tests_run`, `tests_below_0.05` and the skipped checks. Both the Cox simulation and the censoring comparison count as tests.

[View an example report](research/binary_count_pilot/sato2011/baseline_auto.md)

## Quick start

Use Python 3.10 or later. From the repository root, run the following commands to reproduce the example above.

```sh
python -m pip install numpy
python scripts/validate_input.py examples/one_hr.json
python scripts/run_audit.py examples/one_hr.json --out demo.findings.json --report demo.md
```

Open `demo.md` to review the result. For papers with many tests, the Markdown report shows the 15 smallest p-values. The JSON file contains all findings, assumptions and calculation details.

### Input for the Python scripts

Use **one UTF-8 JSON file per paper** with a stable `paper.id`. Include only the sections you can fill, even if that means a single baseline table. Write counts as integers and printed decimals as strings to preserve trailing zeros such as the one in `"0.60"`.

| Result in the paper | JSON field |
| --- | --- |
| Baseline characteristics | `baseline.variables[]` or several tables in `baselines[]` |
| Hazard ratios and forest plots | `endpoints[].hr_rows[]` |
| Kaplan–Meier landmarks and risk tables | `endpoints[].arms[]` |
| Binary effects and subgroup counts | `consistency.ratios[]`, `consistency.binary_partitions[]` and `consistency.binary_rare[]` |
| Repeated events and incidence rate ratios | `count_outcomes[]` |
| Percentages, totals, reported tests and rates | `consistency` |

See the [input guide](INPUT.md) for arm order, missing values and method flags. The [multi-section example](examples/minimal.json) shows how to combine results in one file.

### Run a batch

```sh
python scripts/validate_input.py examples/
python scripts/run_audit.py examples/ --out results/
```

Use your own input folder in place of `examples/`. Sieve processes JSON files directly in that folder, skipping `*.findings.json` and subfolders. It writes a Markdown report and JSON findings for each file it processes successfully.

Start with `results/levels.csv`. An `error` row means Sieve could not process the file. An `unrated` row means processing succeeded but Sieve could not assign a level.

### Working from a PDF

If you need the page text or images to locate the results, install the optional PDF tools and run the converter.

```sh
python -m pip install pypdfium2 Pillow
python scripts/pdf_to_text.py paper.pdf --png
```

The converter saves text and page images in `paper_text/`. Use them to prepare the JSON input, or follow [SKILL.md](SKILL.md) for the AI-assisted workflow. You can skip this step if you already have a PDF parser.

## Repository guide

| Location | Purpose |
| --- | --- |
| [INPUT.md](INPUT.md), [schema](schema/extraction.schema.json), [examples](examples/) | Field definitions and examples you can run |
| [validate_input.py](scripts/validate_input.py), [run_audit.py](scripts/run_audit.py), [grading.py](scripts/grading.py), [consistency_grading.py](scripts/consistency_grading.py) | Validate inputs, run checks and assign review levels |
| [baseline_table_check.py](scripts/baseline_table_check.py) | Baseline arithmetic and balance |
| [cox_gap.py](scripts/cox_gap.py), [forest_local.py](scripts/forest_local.py), [censor_grid.py](scripts/censor_grid.py) | Survival precision, subgroup comparisons and censoring |
| [hr_checks.py](scripts/hr_checks.py), [km_checks.py](scripts/km_checks.py) | Additional checks on hazard ratios and survival summaries |
| [outcome_models.py](scripts/outcome_models.py), [conditional_outcomes.py](scripts/conditional_outcomes.py), [count_outcome_check.py](scripts/count_outcome_check.py), [consistency_check.py](scripts/consistency_check.py) | Binary outcomes, repeated events and checks on reported statistics |
| [tests/](tests/), [research/](research/), [references/](references/) | Regression cases, method development and background notes |

## Tests and research data

Run `python tests/run_tests.py` to check the software against published examples and synthetic cases. Estimating a false-positive rate for a new collection of trials requires a separate study.

For a larger study, the optional commands below fetch open-access articles in XML where available and summarize the checks by paper and sample. Replace `you@example.org` with your contact address.

```sh
python scripts/fetch_samples.py --set control --n 300 --email you@example.org --no-pdf --out samples
python scripts/fetch_samples.py --set retracted --n 200 --email you@example.org --no-pdf --out samples
python scripts/calibrate.py --samples samples --out calibration
```

You can run these commands independently of the JSON workflow. Review each automatic extraction against the paper before assigning it a priority level.
