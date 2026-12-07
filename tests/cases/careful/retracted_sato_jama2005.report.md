# Outcome audit: retracted_sato_jama2005

Sato Y et al. Effect of folate and mecobalamin on hip fractures in patients with stroke. JAMA 2005;293:1082 (retracted 2016)

**Level 2 - human check of the flagged items** (provisional, uncalibrated). 1 item is infeasible at outcome level (T1/T1c).

Axes: reporting errors 0, outcome-incompatible items 1 (plus 0 under an inferred premise), rarity p (Bonferroni) 0.07314001407127868, soft-flag items 1.

Wording rule: findings state incompatibility with the *stated analysis conventions*; they do not establish error, misconduct or fabrication. Verdicts are infeasible / not excluded / cannot be determined: nothing is ever 'passed'.

Evidence labels: T1 = infeasible under every standard convention; T1c = infeasible given a convention the paper states; T1c-inferred = given a convention we inferred (not stated: weaker); T3 = implausible under an explicit null (max-p over rounding); soft = uncalibrated signal.

| Evidence | Verdict | Check | Item | Finding | Margin / p |
|---|---|---|---|---|---|
| T1c | infeasible | A.km.nested_risk_table | All fractures vs Hip fracture / Folate+B12 | At risk for the broader endpoint exceeds the narrower one at t=12: 299 > 298. Anyone still at risk of a first event of any kind is also still at risk of the narrower event. |  |
| soft | flag | C.km.person_time_bound | Hip fracture / Placebo | 27 events over at most 580.3 person-years (risk table) gives at least 46.5 per 1000 PY; printed 43. The denominator exceeds the time patients can have been at risk. | -3.025 |

## Coverage

- A.cons: 9 run, 0 not applicable
- A.hr_ci: 8 run, 0 not applicable
- A.km: 13 run, 0 not applicable
- A.t1: 6 run, 0 not applicable
- B.t1: 3 run, 0 not applicable
- C.km: 1 run, 0 not applicable
- info.hr_ci: 2 run, 0 not applicable

## Assumptions and premises behind the findings

- no late entry; risk table counts R(t-) at the printed times
- PT = observed time at risk (not n x planned follow-up)
- the two analyses use the same censoring rules (stated)
