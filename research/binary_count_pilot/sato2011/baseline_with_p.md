# Sieve: baseline_with_p

Sato, Iwamoto & Honda (2011), J Stroke Cerebrovasc Dis 20:41-46 (retracted). DOI 10.1016/j.jstrokecerebrovasdis.2009.10.007

**Level 2**. C2 on 8 consistency rows. Table 1, p. 43 (A.cons.test_p.categorical) has 7/7 distinct conflicts.

Tests run: 13; smallest p 0.157; 0 with p < 0.05. Levels are provisional and are not probabilities of error or misconduct.

## Audit tests (individual p values, unadjusted)

| Check | Item | Finding | Severity / p | Source |
|---|---|---|---|---|
| B.t1.balance | Table 1 / Walking aid | Fixed-margin balance: Q=0.31151, lower tail=0.15688. | p=0.157 |  |
| B.t1.balance | Table 1 / Hypercholesterolemia | Fixed-margin balance: Q=0.068505, lower tail=0.39854. | p=0.399 |  |
| B.t1.balance | Table 1 / Hypertension | Fixed-margin balance: Q=0.21026, lower tail=0.50807. | p=0.508 |  |
| B.t1.similarity | Table 1 | Proschan-Shaw L2 = 3.066 over 5 continuous variables (chi2 with 1 df each): lower tail 0.514 assuming every pair of variables correlated at rho = 0.75 (sensitivity: rho 0.5 -> 0.41, 0.9 -> 0.55, 1 -> 0.57). | p=0.514 | Table 1, p. 43 |
| B.t1.balance | Table 1 / Lacunar_vs_atherothrombotic | Fixed-margin balance: Q=0.23563, lower tail=0.53299. | p=0.533 |  |
| B.t1.balance | Table 1 / Diabetes | Fixed-margin balance: Q=0.24848, lower tail=0.54485. | p=0.545 |  |
| B.t1.balance | Table 1 / Infarction | Fixed-margin balance: Q=0.51789, lower tail=0.66256. | p=0.663 |  |
| B.t1.variable | Table 1 / Age | Single variable p in [0.648, 0.824] over rounding cells. | p=0.704 | Table 1, p. 43 |
| B.t1.balance | Table 1 / Smoker | Fixed-margin balance: Q=0.61654, lower tail=0.70486. | p=0.705 |  |
| B.t1.variable | Table 1 / Illness_duration | Single variable p in [0.597, 1] over rounding cells. | p=0.806 | Table 1, p. 43 |
| B.t1.variable | Table 1 / BMI | Single variable p in [0.549, 0.726] over rounding cells. | p=0.902 | Table 1, p. 43 |
| B.t1.variable | Table 1 / Hospitalization_duration | Single variable p in [0.235, 1] over rounding cells. | p=1 | Table 1, p. 43 |
| B.t1.variable | Table 1 / Barthel | Single variable p in [0.368, 1] over rounding cells. | p=1 | Table 1, p. 43 |

## Consistency checks

Discrepancy rows before deduplication — C1 0, C2 8, C3 0.

Published p values are checked for agreement and do not enter the audit p minimum.

| Table | Family | Distinct conflicts / checked | Systematic |
|---|---|---|---|
| Table 1, p. 43 | A.cons.test_p.continuous | 0/5 | no |
| Table 1, p. 43 | A.cons.test_p.categorical | 7/7 | yes |
| Table 1, p. 43 | A.t1.level_sum | 0/14 | no |

| Grade / status | Check | Item | Finding | Reason | Source |
|---|---|---|---|---|---|
| C2 | A.cons.test_p | Infarction | Printed p 0.76 outside reconstructed values (Pearson 0.47174, Yates 0.63139, Fisher exact 0.63191). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Lacunar_vs_atherothrombotic | Printed p 0.67 outside reconstructed values (Pearson 0.62738, Yates 0.80823, Fisher exact 0.80859). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Hypertension | Printed p 0.83 outside reconstructed values (Pearson 0.64657, Yates 0.81866, Fisher exact 0.81891). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Diabetes | Printed p 0.70 outside reconstructed values (Pearson 0.61814, Yates 0.80317, Fisher exact 0.8036). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Hypercholesterolemia | Printed p 0.86 outside reconstructed values (Pearson 0.79353, Yates 1, Fisher exact 1). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Smoker | Printed p 0.53 outside reconstructed values (Pearson 0.43234, Yates 0.60065, Fisher exact 0.60146). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Walking aid | Printed p 0.95 outside reconstructed values (Pearson 0.85577). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| C2 | A.cons.test_p | Hemorrhage | Printed p 0.60 outside reconstructed values (Pearson 0.47174, Yates 0.63139, Fisher exact 0.63191). | Systematic discrepancies in this table and family | Table 1, p. 43 |
| Pass | A.cons.test_p | Age | Printed p 0.69 attainable (pooled t (rounding range)). |  | Table 1, p. 43 |
| Pass | A.cons.test_p | BMI | Printed p 0.71 attainable (pooled t (rounding range)). |  | Table 1, p. 43 |
| Pass | A.cons.test_p | Illness_duration | Printed p 0.74 attainable (pooled t (rounding range)). |  | Table 1, p. 43 |
| Pass | A.cons.test_p | Hospitalization_duration | Printed p 0.75 attainable (pooled t (rounding range)). |  | Table 1, p. 43 |
| Pass | A.cons.test_p | Barthel | Printed p 0.88 attainable (pooled t (rounding range)). |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Infarction / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Infarction / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Lacunar_vs_atherothrombotic / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Lacunar_vs_atherothrombotic / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Hypertension / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Hypertension / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Diabetes / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Diabetes / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Hypercholesterolemia / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Hypercholesterolemia / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Smoker / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Smoker / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Walking aid / Alphacalcidol | Category counts compatible with n = 41. |  | Table 1, p. 43 |
| Pass | A.t1.level_sum | Table 1 / Walking aid / Alendronate | Category counts compatible with n = 41. |  | Table 1, p. 43 |

