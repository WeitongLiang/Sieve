# Outcome audit: circj-kyoto-heart-lvh

Shiraishi J et al. Circ J 2011;75:806 (KYOTO HEART sub-analysis)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). Tier-B Bonferroni p = 1.5e-08; also 9 item(s) infeasible under an inferred premise.

Axes: reporting errors 16, outcome-incompatible items 0 (plus 9 under an inferred premise), rarity p (Bonferroni) 1.4743633869329642e-08, soft-flag items 2.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1 | infeasible | A.cons.test_p | Table 1/2 Current smokers LVH- | Printed p 0.5210 not attainable from the printed data: {'Pearson': [0.70015, 0.70015], 'Yates': [0.73934, 0.73934]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Obesity LVH- | Printed p 0.7002 not attainable from the printed data: {'Pearson': [0.28613, 0.28613], 'Yates': [0.30605, 0.30605]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Diabetes LVH- | Printed p 0.2861 not attainable from the printed data: {'Pearson': [0.53036, 0.53036], 'Yates': [0.56203, 0.56203]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Dyslipidemia LVH- | Printed p 0.5304 not attainable from the printed data: {'Pearson': [0.37448, 0.37448], 'Yates': [0.40045, 0.40045]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Heart failure LVH+ | Printed p 0.1858 not attainable from the printed data: {'Pearson': [0.18643, 0.18643], 'Yates': [0.23229, 0.23229], 'Fisher exact': [0.20588, 0.20588]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Heart failure LVH- | Printed p 0.0010 not attainable from the printed data: {'Pearson': [0.0011, 0.0011], 'Yates': [0.00152, 0.00152]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 CCB LVH+ | Printed p 0.5054 not attainable from the printed data: {'Pearson': [0.24801, 0.24801], 'Yates': [0.27817, 0.27817], 'Fisher exact': [0.25818, 0.25818]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 ACE inhibitor LVH+ | Printed p 0.2480 not attainable from the printed data: {'Pearson': [0.42351, 0.42351], 'Yates': [0.47672, 0.47672], 'Fisher exact': [0.42617, 0.42617]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 ACE inhibitor LVH- | Printed p 0.1630 not attainable from the printed data: {'Pearson': [0.68621, 0.68621], 'Yates': [0.72588, 0.72588]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Beta-blocker LVH+ | Printed p 0.4235 not attainable from the printed data: {'Pearson': [0.72245, 0.72245], 'Yates': [0.79076, 0.79076], 'Fisher exact': [0.78756, 0.78756]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Beta-blocker LVH- | Printed p 0.9440 not attainable from the printed data: {'Pearson': [0.33122, 0.33122], 'Yates': [0.35977, 0.35977]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Alpha-blocker LVH+ | Printed p 0.7225 not attainable from the printed data: {'Pearson': [0.97425, 0.97425], 'Yates': [1.0, 1.0], 'Fisher exact': [1.0, 1.0]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Thiazide LVH+ | Printed p 0.9743 not attainable from the printed data: {'Pearson': [0.52139, 0.52139], 'Yates': [0.66138, 0.66138], 'Fisher exact': [0.54873, 0.54873]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Anti-aldosterone LVH+ | Printed p 0.5214 not attainable from the printed data: {'Pearson': [0.16547, 0.16547], 'Yates': [0.24587, 0.24587], 'Fisher exact': [0.18133, 0.18133]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Other diuretics LVH+ | Printed p 0.5210 not attainable from the printed data: {'Pearson': [0.51509, 0.51509], 'Yates': [0.61773, 0.61773], 'Fisher exact': [0.5463, 0.5463]}. |  |
| T1 | infeasible | A.cons.test_p | Table 1/2 Fibrate LVH- | Printed p 0.1672 not attainable from the printed data: {'Pearson': [0.1685, 0.1685], 'Yates': [0.2162, 0.2162]}. |  |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Primary endpoint / LVH+ | With D1=23, D0=52 and HR 0.45, a Wald p cannot be below 0.00122 (LR/score: 0.000455); printed 0.00097. | -0.09863 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Primary endpoint / LVH- | With D1=61, D0=102 and HR 0.59, a Wald p cannot be below 0.000925 (LR/score: 0.00062); printed 0.00042. | -0.3376 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Stroke / LVH- | With D1=17, D0=33 and HR 0.51, a Wald p cannot be below 0.0221 (LR/score: 0.0157); printed 0.01904. | -0.06483 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Angina pectoris / LVH- | With D1=18, D0=28 and HR 0.64, a Wald p cannot be below 0.133 (LR/score: 0.124); printed 0.12844. | -0.01444 |
| T1c-inferred | infeasible | A.hr_ci.p_floor | Combined CV event / LVH- | With D1=32, D0=48 and HR 0.72, a Wald p cannot be below 0.142 (LR/score: 0.134); printed 0.13601. | -0.01739 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | Primary endpoint / LVH+ | CI too narrow for the reported events (arm bound): max feasible log-width 0.96940 < required 0.98162. | -0.01222 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | Stroke / LVH- | CI too narrow for the reported events (arm bound): max feasible log-width 1.16643 < required 1.17026. | -0.003823 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | Angina pectoris / LVH- | CI too narrow for the reported events (arm bound): max feasible log-width 1.17974 < required 1.18425. | -0.004508 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | Lower limb arterial obstruction / LVH- | CI too narrow for the reported events (arm bound): max feasible log-width 2.02857 < required 2.02876. | -0.0001896 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | Dialysis or doubling creatinine / LVH+ | CI too narrow for the reported events (arm bound): max feasible log-width 3.39323 < required 3.39476. | -0.001529 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | All cause mortality / LVH+ | CI too narrow for the reported events (arm bound): max feasible log-width 1.72091 < required 1.72853. | -0.007614 |
| T1c-inferred | infeasible | A.hr_ci.wald_width_arm | All cause mortality / LVH- | CI too narrow for the reported events (arm bound): max feasible log-width 1.39403 < required 1.39652. | -0.002493 |
| T3 | implausible | B.cons.p_equals_one | 3 of 38 continuous comparisons | 3 of 38 four-decimal p values for continuous variables are printed as 1.0000; P = 1.1e-09 if they were computed from raw data. | p=1.05e-09 |
| soft | flag | C.hr_ci.method_dependent | Primary endpoint / LVH- | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.method_dependent | Angina pectoris / LVH+ | Fails under Wald but not under standard LR: incompatibility depends on the CI construction; check Methods/SMP for profile-likelihood CIs. |  |
| soft | flag | C.hr_ci.p_floor | Angina pectoris / LVH+ | With D1=4, D0=16 and HR 0.25, a Wald p cannot be below 0.0119 (LR/score: 0.00166); printed 0.00782. [test not known to be Wald] | -0.1809 |
| soft | flag | C.hr_ci.wald_width_arm | Primary endpoint / LVH- | CI too narrow for the reported events (arm bound): max feasible log-width 0.62643 < required 0.63446. [Wald only; standard LR interval not excluded] | -0.008033 |
| soft | flag | C.hr_ci.wald_width_arm | Angina pectoris / LVH+ | CI too narrow for the reported events (arm bound): max feasible log-width 2.18407 < required 2.19131. [Wald only; standard LR interval not excluded] | -0.00724 |
| info | flag | info.hr_ci.rounding_rescued | Primary endpoint / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.081 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Stroke / LVH+ | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.018 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Angina pectoris / LVH+ | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.068 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Acute MI / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.002 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Heart failure / LVH+ | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.011 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Heart failure / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.012 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Dissecting aneurysm / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.015 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Combined CV event / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.011 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Cardiovascular death / LVH+ | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.022 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |
| info | flag | info.hr_ci.rounding_rescued | Cardiovascular death / LVH- | At the printed digits the CI is narrower than the arm-specific information bound (ratio 1.017 > 1); only rounding of the printed endpoints reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only. |  |

## Coverage

- A.cons: 129 run, 0 not applicable
- A.hr_ci: 102 run, 0 not applicable
- B.cons: 1 run, 0 not applicable
- B.subgroup_underdispersion: 10 run, 0 not applicable
- B.t1: 3 run, 0 not applicable
- C.hr_ci: 26 run, 0 not applicable
- info.hr_ci: 31 run, 0 not applicable

## Assumptions and premises behind the findings

- 95% interval with z=1.95996
- unweighted, unpenalized Cox fit; model-based variance
- closed two-sided rounding cells of the printed digits
- log-Wald interval
- PREMISE INFERRED, not stated: CI method taken as Wald because it is symmetric on the log scale and the printed p equals the Wald p implied by the CI. Under a profile-likelihood CI this row is not excluded.
- Wald-type test from an unweighted Cox fit, model-based variance
- PREMISE INFERRED: test taken as Wald or LR (not a score/log-rank test), which the paper does not state
