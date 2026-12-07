Published clinical trials don't usually come with individual patient data, which makes them hard to verify. **Sieve** is a first-pass screening tool (and AI skill) that checks whether the summary numbers printed in a trial report—Table 1, hazard ratios, Kaplan–Meier summaries, event counts, and protocol details—actually fit together.

The goal is **triage, not a verdict**. Sieve gives a rough sense of whether a paper's numbers look solid or off, and pushes suspicious papers to the front of the queue for a human statistician to inspect. A flag never proves fraud or even an error on its own; it only says *"these printed numbers cannot come from the analysis the paper claims to have run"* or *"this pattern is very unlikely by chance."*

In practice, an AI assistant reads the paper, pulls the printed numbers into a JSON file, and writes up the summary. All the actual math is done by plain Python scripts in `scripts/` (standard library only—no external packages needed).

---

## How the checks are layered

Not all red flags mean the same thing. A typo in a percentage is very different from a confidence interval that violates basic Cox regression math, which is again different from a baseline table that looks a little too neat. Sieve splits findings into three tiers:

* **Tier A — Hard contradictions (`infeasible` / `not_excluded` / `cannot_determine`)**  
  No underlying dataset of integers or unrounded numbers can reproduce what was printed. Notice that nothing ever "passes"—if a check doesn't fire, the paper is simply *not excluded*. Whenever a floating-point check lands within `1e-9` of the boundary, Sieve refuses to call it and outputs `cannot_determine`.  
  Each Tier-A failure also states what it relies on:
  * **T1 (`none`)**: Impossible under *any* standard statistical convention (pure math).
  * **T1c (`stated`)**: Impossible given a method the paper or its SAP explicitly says it used (e.g., "Wald 95% CI" or "unadjusted Poisson regression").
  * **T1c-inferred (`inferred`)**: Impossible only under a method we inferred from the numbers themselves (for example, inferring a Wald CI because it's symmetric on the log scale and matches the printed $p$-value). These are reported, but weighted lower than T1/T1c.

* **Tier B — Statistical rarity (`implausible` / `not_excluded`)**  
  The numbers are mathematically possible, just very unlikely under an explicit null model (like simple randomization or an i.i.d. Poisson process). To avoid punishing papers for rounding, every Tier-B test uses the **max-$p$ rule**: Sieve searches over all unrounded values consistent with the printed digits and reports the *largest* (most generous) $p$-value. When a paper has multiple Tier-B tests, they are combined only with Bonferroni, since the same patients sit behind every test.

* **Tier C — Soft flags (`flag` / `not_excluded`)**  
  Things that look odd and deserve a human pair of eyes, but don't have a sharp contradiction or a calibrated null—like a Wald-only CI failure when the paper never says how the CI was computed, a mismatch with the protocol, or weird-looking Kaplan–Meier curves.

Across the board, Sieve follows one rule: **never shrink the feasible set.** Rounding cells are closed intervals, integer checks use exact rational arithmetic, and if a table or number can be read in two ways (say, ITT vs. treated), Sieve checks all plausible readings and takes their union.

---

## What gets checked (and the intuition behind it)

### 1. Baseline tables (Table 1)
`scripts/baseline_table_check.py`

In a genuine randomized trial, Table 1 has two basic properties: the arithmetic works out, and the two arms differ by about as much as random sampling predicts—neither suspiciously identical nor wildly out of balance.

* **Basic arithmetic (Tier A):** Category counts have to sum to the arm total $n$, printed percentages have to match $\text{count}/n$ after rounding, and medians have to sit inside the reported IQR and min–max range.
* **Bounded standard deviations (Tier A / C):** If a trial only enrolls patients within a fixed eligibility window $[a, b]$ (like age 18–65, or a 0–10 symptom scale), a variable with mean $m$ cannot have an arbitrarily large SD—it is strictly capped by the Bhatia–Davis bound $\sqrt{(m-a)(b-m)}$. Exceeding that cap is Tier A; violating tighter log-concave shape bounds is a Tier-C flag.
* **Randomization balance (Tier B):** Following Carlisle's approach, Sieve runs exact one-way ANOVA $F$ tests (pooled $t$ for two arms) on continuous baseline variables and combines them with Stouffer's method in both tails ("too similar" and "too different"), using max-$p$ over rounding. For categorical variables, it only checks the **"too different"** tail with Pearson's $\chi^2$, because discreteness breaks the "too similar" tail. Stratification variables are excluded since their balance is forced by design.

### 2. Survival outcomes
`scripts/hr_ci_check.py` · `scripts/risk_table_info_bound.py` · `scripts/km_summary_check.py`

Sieve **never** reads numbers off curve pixels. Every survival check works strictly from printed text: hazard ratios, confidence intervals, $p$-values, medians, landmark rates, and number-at-risk tables.

* **Hazard ratios and confidence intervals (Tier A / C):** In a standard unweighted, unpenalized Cox model, each event contributes at most $1/4$ unit of Fisher information. That puts a hard floor on how narrow a confidence interval can be: $\text{SE}^2 \ge 4/D$ given total events $D$, or $\text{SE}^2 \ge 1/D_1 + 1/D_0$ when arm event counts are printed. Wald CIs also have to be symmetric on the log scale, profile-likelihood CIs have their own one-sided width floors, and printed $p$-values cannot beat what the information bound allows. Sieve checks all of this jointly over the rounding cells using the exact reported CI level (e.g., 95%, or 97.38% after alpha spending). If the paper doesn't state its CI method, a row only fails Tier A if it breaks *both* Wald and likelihood-ratio bounds; Wald-only failures stay Tier C.
* **Risk-table information bound (Tier A):** When a paper prints a number-at-risk table for an unstratified, treatment-only Cox model, those counts pin down the risk sets inside each time interval. Using Lagrangian duality, Sieve computes a tighter upper bound on the observed Cox information directly from the risk table—catching CIs that look fine under $1/D_1 + 1/D_0$ alone, but are still too narrow given how fast patients dropped out of the risk set.
* **Kaplan–Meier summaries (Tier A / C):** Risk tables should start at $n$ (for ITT) and never go up; landmark survival $S(t)$ should never increase over time and must agree with the printed median ($S(t) \le 0.5$ once $t \ge \text{median}$). Because $S(t)$ and the risk table together constrain how many patients could have been censored or had events by time $t$, Sieve checks whether valid integer censoring counts exist, whether remaining events still fit before the end of follow-up, and whether landmark CIs respect the Greenwood variance floor (taking the union over plain, log, and log-log scales).

### 3. Count outcomes
`scripts/count_outcome_check.py`

Event counts—asthma exacerbations, seizures, hospitalizations, falls—are non-negative integers. That makes them surprisingly rigid: once you print $n$, the mean, SD, median, max, and the share of patients with zero (or $\ge k$) events, very few integer datasets can actually produce all of those summaries at once.

* **Single-arm integer feasibility (Tier A):** Sieve searches over all integer triples $(E, K, M)$—total events, number of patients with $\ge 1$ event, and maximum count—that match the printed mean (GRIM) and percentages. It checks Markov bounds ($E \ge K$ and "at least $k$" rows), support bounds ($K \le E \le KM$), exact variance floors (spreading events as evenly as integers allow) and ceilings (integer Bhatia–Davis given $M$), and median-vs-zero rules (across all median conventions). Even if every summary looks fine on its own, a **joint check** tests whether a single $(E, K, M)$ can satisfy all of them simultaneously.
* **Rates, rate ratios, and incidence tables (Tier A / C):** Checks that $\text{rate} \times \text{person-time}$ recovers an integer event count, that unadjusted Poisson rate ratios match crude ratios, and that Poisson (or covariate-free negative binomial) Wald CIs aren't narrower than the precision floor $2z\sqrt{1/E_1 + 1/E_0}$. For multi-row adverse-event or incidence tables ("rate per 100 PY with 95% CI"), Sieve infers the implied integer events and checks whether rows measured over the same exposure share a consistent person-time.
* **Count under-dispersion (Tier B):** Real clinical event counts are usually Poisson or over-dispersed ($\text{variance} \ge \text{mean}$). When a paper reports a suspiciously small variance for genuine event counts (never scores or days), Sieve tests it against an i.i.d. Poisson null—conditioning on $E$ turns the counts multinomial, so the test doesn't depend on the unknown rate—using max-$p$ over rounding.

### 4. Everything else
`scripts/consistency_check.py` · `scripts/rarity_tests.py` · `scripts/design_check.py` · `references/`

* **Cross-paper arithmetic & test recomputation (Tier A):** Cheap checks that catch both honest typos and sloppy errors—percentages vs. counts (GRIM), subgroup counts summing to the overall total, identical quantities printed differently across text/tables/supplements, and statcheck-style recomputation of $\chi^2$ and $t$-tests from printed tables or summary stats.
* **Subgroup homogeneity & rare counts (Tier B):** Subgroup estimates in a forest plot should bounce around the overall effect according to their sampling error; a lower-tail Cochran's $Q$ test (with max-$p$ over rounding) flags forest plots that look unnaturally uniform. An exact binomial tail test checks unusually low counts (e.g., zero adverse-event discontinuations) against an explicit rate floor $p_{\min}$.
* **Design, SAP, and calendar timeline (Tier A / C):** Compares what the protocol, SAP, and registry say against what the paper reports—Schoenfeld sample-size checks, interim stopping boundaries (Tier A), alpha-spending information fractions implied by non-95% CIs, and whether claimed follow-up durations actually fit between enrollment end and data cut-off (Tier A). Most protocol mismatches stay Tier C because legitimate amendments happen.
* **Manual checklists (Tier C):** Guided review sheets in `references/` for checking appendix derivations, supplement/protocol consistency, and visual Kaplan–Meier curve shape.

---

## Example output

Running Sieve on a retracted trial (`LungTIME-C01`, *Nat Med* 2025, included in `tests/cases/round2/`) produces a Markdown report like this:

> **Outcome audit: `retracted_lungtime_natmed2025`**
>
> **Level 3 — prioritise for human verification** *(provisional, uncalibrated)*.  
> 5 distinct items are infeasible at outcome level (T1/T1c).
>
> *Axes:* reporting errors `1`, outcome-incompatible items `5` (plus `0` under an inferred premise), rarity $p$ (Bonferroni) `1.0`, soft-flag items `4`.
>
> | Evidence | Verdict | Check | Item | Finding |
> | :--- | :--- | :--- | :--- | :--- |
> | T1 | `infeasible` | `A.cons.partition` | PFS forest: PD-L1 | Subgroup events sum to 173, overall is 172. |
> | T1 | `infeasible` | `A.hr_ci.lr_onesided` | PFS / Liver mets / With | One side of the CI is closer to the HR than any LR interval with $D=16$ allows (needs $\ge 0.980$ each side). |
> | T1 | `infeasible` | `A.hr_ci.wald_symmetry` | PFS / Liver mets / With | HR is not the geometric midpoint of the CI for any values inside the rounding cells. |
> | T1 | `infeasible` | `A.hr_ci.lr_onesided` | PFS / PD-L1 / <1% | One side of the CI is closer to the HR than any LR interval with $D=75$ allows (needs $\ge 0.453$ each side). |

By contrast, a clean control trial (`KEYNOTE-826`, *JAMA Oncol* 2026) comes back **Level 0** with zero infeasible or implausible findings, alongside a coverage block listing exactly which checks were run and which didn't apply. You can browse all worked cases in `tests/cases/careful/SUMMARY.md` and `tests/cases/round2/SUMMARY.md`.

---

## How papers are graded right now

Sieve assigns a provisional risk level from **Level 0 to Level 3**. This is strictly a **human-review priority**, not a probability of misconduct.

Honest typos (a wrong denominator, a misprinted percentage) show up all the time in completely legitimate papers, so arithmetic errors (`A.cons`, `A.t1`) are kept on a separate axis and **can never push a paper above Level 1 on their own**.

* **Level 3 — Review first:** 2 or more outcome-level Tier-A contradictions (T1/T1c); *or* 1 contradiction plus a Bonferroni Tier-B $p < 10^{-4}$; *or* 1 contradiction plus soft or inferred-premise signals on at least 2 other items.
* **Level 2 — Targeted human check:** 1 outcome-level Tier-A contradiction (T1/T1c); *or* a Bonferroni Tier-B $p < 10^{-3}$; *or* at least 1 inferred-premise contradiction.
* **Level 1 — Low priority:** Arithmetic/reporting errors (any number) and/or Tier-C soft flags only.
* **Level 0 — Nothing flagged:** No checks triggered (always reported with check coverage).

> **Note:** These cutoffs are currently provisional (`calibrated: false`). The plan is to set final thresholds empirically from base rates across control, retracted, and confirmed-error corpora using `scripts/calibrate.py`.

---

## Quick start & repo layout

* `SKILL.md` — Instructions for the AI assistant (extraction workflow, SAP-first rule, wording guardrails).
* `schema/extraction.schema.json` — JSON format for a single paper's extracted data.
* `scripts/` — All audit scripts (`run_audit.py` entry point, check modules, JATS XML helpers, calibration tools).
* `references/` — Convention tables (`conventions.md`), manual checklists, and roadmap.
* `tests/` — Regression tests, simulation validations, and worked case studies.

**Run an audit on an extracted paper:**
```bash
python scripts/run_audit.py extraction.json --out findings.json --report report.md
```
*(Add `--variants` if the extraction includes alternative readings for ambiguous numbers.)*

**Run the test suite and simulation checks:**
```bash
python tests/run_tests.py
python tests/sim_validate_info_bound.py 400
python tests/sim_validate_baseline.py 1500
```

**Download open-access corpora and run calibration:**
```bash
cd Sieve
python scripts/fetch_samples.py --set control   --n 300 --email your@email.com
python scripts/fetch_samples.py --set retracted --n 200 --email your@email.com
python scripts/fetch_samples.py --set zenodo    --email your@email.com
python scripts/calibrate.py --samples ../samples --out ../calibration
```
*(Add `--no-pdf` to fetch JATS XML only.)*
