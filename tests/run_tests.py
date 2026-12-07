"""Regression tests: python tests/run_tests.py  (from the outcome-audit folder)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.path.insert(0, HERE)

import run_audit  # noqa: E402
from km_summary_check import censoring_bounds  # noqa: E402
from consistency_check import grim_pct  # noqa: E402

fails = 0


def check(name, cond):
    global fails
    print(("PASS " if cond else "FAIL ") + name)
    fails += not cond


def audit(case):
    ext = json.load(open(os.path.join(HERE, "cases", case), encoding="utf-8"))
    fs = run_audit.run_all(ext)
    return fs, run_audit.grade(fs)


# memo section 6 examples
check("censoring bounds n=100,R=60,S=.70 -> [10,14]", censoring_bounds(100, 60, .70, .70) == (10, 14))
check("censoring bounds S=0.60 rounded -> [0,0]", censoring_bounds(100, 60, .595, .605) == (0, 0))
# GRIM for percentages
check("136/553 cannot print 25.5%", 136 not in grim_pct(553, "25.5"))
check("136/533 prints 25.5%", 136 in grim_pct(533, "25.5"))

# LungTIME: memo section 5 -> exactly two rows fail, level 3
fs, g = audit("lungtime_os_forest.json")
check("LungTIME failing rows", g["outcome_tierA_items"] == ["OS / PD-L1 / <1%", "OS / Tumor burden / >=80 mm"])
check("LungTIME level 3", g["level"] == 3)
liver = [f for f in fs if f.item == "OS / Liver metastasis" and f.check.startswith("B.")][0]
check("LungTIME liver under-dispersion p = 0.05361 at printed values (memo App. B)",
      abs(liver.details["p_printed"] - 0.05361) < 5e-5)
check("LungTIME liver max-p over rounding >= printed-value p", liver.p_value >= liver.details["p_printed"])

# NIAGARA: clean trial with one typo -> level 1, no outcome Tier-A item
fs, g = audit("niagara.json")
check("NIAGARA no outcome Tier-A failure", g["outcome_tierA_items"] == [])
check("NIAGARA level 1 (136/553 typo)", g["level"] == 1)

# CheckMate 816: non-95% CIs parsed, level 0
fs, g = audit("checkmate816.json")
check("CheckMate 816 level 0", g["level"] == 0)
check("CheckMate 816 99.67%/95% CI ratio consistent",
      any(f.check == "A.hr_ci.multi_level" and f.status == "not_excluded" for f in fs))

# Table 1 on NIAGARA: arithmetic passes, rarity unremarkable
import baseline_table_check  # noqa: E402
ext = json.load(open(os.path.join(HERE, "cases", "niagara.json"), encoding="utf-8"))
t1 = baseline_table_check.run(ext["baseline"])
check("NIAGARA Table 1 no arithmetic failure", not any(f.status == "infeasible" for f in t1))
check("NIAGARA Table 1 categorical not flagged",
      all(f.status == "not_excluded" for f in t1 if f.check.startswith("B.")))

# risk-table information bound: NIAGARA OS treated as unstratified Wald (demo)
import risk_table_info_bound  # noqa: E402
spec = run_audit._rt_info_spec(ext["endpoints"][1])
spec.update(stratified=False, ci_method="wald")
r = risk_table_info_bound.check(spec)[0]
check("risk-table bound passes on NIAGARA OS (demo)", r.status == "not_excluded")
# a deliberately narrowed CI must fail
spec2 = dict(spec, lo="0.62", hi="0.90")
check("risk-table bound fails for an artificially narrow CI",
      risk_table_info_bound.check(spec2)[0].status == "infeasible")

# alpha spending: CheckMate 816 97.38% CI -> information fraction ~0.777
import design_check  # noqa: E402
t = design_check.implied_fraction(0.05, 1 - 0.9738, "obf")
check("OBF first-look fraction for 97.38% CI = 0.777", abs(t - 0.777) < 0.001)

# regex pre-extraction
import auto_extract  # noqa: E402
d = auto_extract.extract("hazard ratio for death, 0\u00b775; 95% CI, 0\u00b759 to 0\u00b793; "
                         "deaths 136/553 (25.5%)")
check("auto_extract HR triple", [(r["hr"], r["lo"], r["hi"]) for r in d["endpoints"][0]["hr_rows"]]
      == [("0.75", "0.59", "0.93")])
check("auto_extract count", d["consistency"]["counts"][0]["den"] == 553)

# careful extractions of retracted trials (tests/cases/careful)
fs, g = audit("careful/PMC9586802.json")
check("anlotinib (Disease Markers): timeline infeasible -> outcome Tier A",
      g["outcome_tierA_items"] == ["anlotinib / timeline"])
fs, g = audit("careful/PMC12570275.json")
check("PREVENT-TAHA8: no outcome Tier A; 6 reporting errors (incl. 2 Poisson rate CIs)", g["axes"]["reporting_errors"] == 6
      and g["outcome_tierA_items"] == [])
check("PREVENT-TAHA8: age SD incompatible with 18-65 eligibility under log-concavity",
      sum(f.check == "C.t1.bounded_sd_logconcave" for f in fs) == 2)
fs, g = audit("careful/PMC7734005.json")
check("KEYNOTE-024 Japan (retracted for extensive corrections): level 0", g["level"] == 0)

fs, g = audit("careful/PMC9526592.json")
check("TEVAR (Disease Markers): median 'reached' contradicts 2-y survival -> outcome Tier A",
      len(g["outcome_tierA_items"]) == 2)
fs, g = audit("careful/circj-kyoto-heart-lvh.json")
check("KYOTO HEART LVH: CI/p-floor failures rest on inferred premises (Wald, not score) -> 9 items",
      g["axes"]["inferred_premise_items"] == 9 and g["outcome_tierA_items"] == [])
check("KYOTO HEART LVH: level 2 under the no-false-conviction discipline (was 3)", g["level"] == 2)
check("KYOTO HEART LVH: three p = 1.0000 flagged", any(f.check == "B.cons.p_equals_one" for f in fs))
fs, g = audit("careful/control_PMC13623064.json")
check("PIVOTAL (control): no outcome Tier A, level <= 1", g["outcome_tierA_items"] == [] and g["level"] <= 1)
fs, g = audit("careful/control_PMC13777004.json")
check("FRAGILE (control): as-treated typo found, level 1", g["level"] == 1)

fs, g = audit("careful/PMC12570275.json")
check("PREVENT-TAHA8: Greenwood floor violated, estimator not stated -> soft flag only",
      any(f.check == "C.km.greenwood_floor" for f in fs))

# Greenwood floor: an honest KM CI (no censoring, N=100, 20 events) is not excluded,
# a CI 15% too narrow on every scale is infeasible
from km_summary_check import greenwood_floor  # noqa: E402
import math as _m  # noqa: E402
S, N = 0.8, 100
se = _m.sqrt(S * (1 - S) / N)
check("Greenwood floor: exact no-censoring plain CI not excluded",
      greenwood_floor(N, (S, S), (S - 1.96 * se,) * 2, (S + 1.96 * se,) * 2)[0])
check("Greenwood floor: CI 15% too narrow on every scale -> infeasible",
      not greenwood_floor(N, (S, S), (S - 0.85 * 1.96 * se,) * 2, (S + 0.85 * 1.96 * se,) * 2)[0])

# union over ambiguous readings: a LungTIME row stays infeasible only if it fails
# under every reading of its event counts
import copy  # noqa: E402
ext = json.load(open(os.path.join(HERE, "cases", "lungtime_os_forest.json"), encoding="utf-8"))
alt = copy.deepcopy(ext)
for ep in alt["endpoints"]:
    for r in ep["hr_rows"]:
        if r.get("label") == "OS / PD-L1 / <1%":
            r["events_total"] *= 2          # e.g. events counted in a different window
u = run_audit.union_over_readings(run_audit.run_all(ext), [run_audit.run_all(alt)])
check("union over readings: a row fixed by the alternative reading is no longer infeasible",
      "OS / PD-L1 / <1%" not in run_audit.grade(u)["outcome_tierA_items"])

# v0.4 real-paper tests of the count / rate modules (controls)
fs, g = audit("careful/control_PMC13639811.json")
check("Ocrelizumab 10-y (control): Table 2 Poisson rate CIs reproducible; only typos -> level 1",
      g["level"] == 1 and g["outcome_tierA_items"] == [])
check("Ocrelizumab: IFN DBP rate rows pin one common person-time",
      any(f.check == "A.count_outcome.rate_common_pt" and f.status == "not_excluded" and "IFN DBP" in f.item
          for f in fs))
fs, g = audit("careful/control_PMC13653501.json")
check("AF pooled IPD (control): 9 Poisson rate differences and 36 Table-1 tests reproducible -> level 0",
      g["level"] == 0 and sum(f.check == "A.count_outcome.rate_difference" for f in fs) == 9)
import count_outcome_check as _C  # noqa: E402
_rd = json.load(open(os.path.join(HERE, "cases", "careful", "control_PMC13653501.json")))["count_outcomes"][0]
for k, v in (("lo", "-4.24"), ("p", "0.010"), ("rd", "-2.51")):
    _s = dict(_rd, rows=[dict(_rd["rows"][0], **{k: v})])
    check(f"AF rate difference: perturbed {k}={v} -> infeasible",
          [f.status for f in _C.check_rate_difference(_s)] == ["infeasible"])
fs, g = audit("careful/control_PMC13522608.json")
check("ICWIP (control): HR, landmark (Greenwood) and counts -> level 0", g["level"] == 0)

# v0.4 retracted trials with published investigations (Sato, Bezwoda)
fs, g = audit("careful/retracted_sato_jama2005.json")
check("Sato JAMA 2005: all-fracture risk set exceeds hip-fracture risk set (299 > 298 at 12 mo) -> T1c, level 2",
      any(f.check == "A.km.nested_risk_table" and f.status == "infeasible" for f in fs) and g["level"] == 2)
check("Sato JAMA 2005: 43 per 1000 PY needs more person-time than the risk table allows (soft)",
      any(f.check == "C.km.person_time_bound" for f in fs))
fs, g = audit("careful/retracted_sato_aim2005_ad.json")
check("Sato Arch Intern Med (AD): abstract 29/24 vs results 27/19 fractures, RR built on 29",
      sum(f.check == "A.cons.cross_ref" and f.hit for f in fs) == 2
      and any(f.check == "A.cons.ratio" and f.hit for f in fs))
fs, g = audit("careful/retracted_bezwoda_jco1995.json")
check("Bezwoda JCO 1995: CR 2/45 with '95% CI 2% to 7%' matches no binomial CI; 54 of 45 patients",
      any(f.check == "A.cons.prop_ci" and f.hit and "2/45" in f.item for f in fs)
      and any(f.check == "A.cons.num_le_den" and f.hit for f in fs))
import consistency_check as _cc  # noqa: E402
check("Binomial CI union: Clopper-Pearson 10/40 = (12.7, 41.2) not excluded",
      _cc._prop_ci({"x": 10, "n": 40, "lo": "12.7", "hi": "41.2"})[0].status == "not_excluded")
import baseline_table_check as _bt  # noqa: E402
check("Exact similarity p: identical counts 169/314 vs 169/314 -> p ~ 0.064",
      abs(_bt.similarity_p_exact(169, 314, 169, 314) - 0.064) < 0.005)

# round 2 (systematic pass over the prepared papers): new checks + headline cases
import hr_ci_check as _hr  # noqa: E402
import km_summary_check as _km  # noqa: E402
_pm = _cc._pooled({"components": [{"n": 500, "mean": "4.2", "sd": "0.4"}, {"n": 500, "mean": "4.2", "sd": "0.4"}],
                   "overall": {"mean": "4.2", "sd": "0.9"}})
check("Pooled SD: two halves with SD 0.4 cannot pool to SD 0.9", any(f.check == "A.cons.pooled_sd" and f.hit for f in _pm))
_pm = _cc._pooled({"components": [{"n": 521, "mean": "4.1", "sd": "0.4"}, {"n": 517, "mean": "4.2", "sd": "1.4"}],
                   "overall": {"mean": "4.2", "sd": "1.1"}})
check("Pooled SD: Jikei women potassium 0.4 / 1.4 -> 1.1 not excluded", not any(f.hit for f in _pm))
_cp = _cc._common_pt({"per": 1000, "rows": [{"label": "a", "events": 54, "rate": "27.4"}, {"label": "b", "events": 7, "rate": "3.6"}]})
check("Common person-time: NAGOYA valsartan rows share one PT", _cp[0].status == "not_excluded")
_cp = _cc._common_pt({"per": 1000, "rows": [{"label": "a", "events": 54, "rate": "27.4"}, {"label": "b", "events": 7, "rate": "5.0"}]})
check("Common person-time: incompatible rows -> soft flag", _cp[0].check == "C.cons.common_pt" and _cp[0].status == "flag")
check("NNT: 1/(74.2-70.1)% in [23.8, 25.0] excludes printed 28 (premise inferred)",
      _cc._nnt({"p1": "74.2", "p0": "70.1", "nnt": "28"})[0].hit)
check("NNT: 1/(75.2-65.6)% = 10.4 allows printed 11", not _cc._nnt({"p1": "75.2", "p0": "65.6", "nnt": "11"})[0].hit)
_pf = _km.person_time_bound({"arm": "A", "risk_table": {"times": [0, 12, 24], "at_risk": [100, 90, 80]},
                             "person_time": "150", "time_units_per_year": 12})
check("Person-time floor: risk table forces >= 170 PY, printed 150 -> infeasible",
      any(f.check == "A.km.person_time_floor" and f.hit for f in _pf))
_tv = _km.check_arm({"arm": "ctDNA+", "time_varying_group": True,
                     "risk_table": {"times": [0, 3, 6], "at_risk": [21, 16, 24]}})
check("Time-varying groups: rising at-risk counts are not flagged", not any(f.hit and f.tier != "info" for f in _tv))
_r = {"label": "x", "hr": "0.69", "lo": "0.51", "hi": "0.95", "p_value": "0.021", "p_sided": 1,
      "events_arm1": 83, "events_arm0": 85, "level": 95}
check("One-sided p accepted when stated (SBRT OS)", not any(f.hit for f in _hr.check_row(_r)))
fs, g = audit("round2/retracted_cooperate_lancet2003.json")
check("COOPERATE: both primary HR rows infeasible (symmetry, LR one-sided) -> level 3", g["level"] == 3)
fs, g = audit("round2/retracted_arginine_jcrco2013.json")
check("Arginine: CI too narrow for 17 vs 6 deaths -> level 3",
      any(f.check == "A.hr_ci.wald_width_total" and f.hit for f in fs) and g["level"] == 3)
fs, g = audit("round2/retracted_lungtime_natmed2025.json")
check("LungTIME PFS forest: PD-L1 events sum to 173 vs overall 172",
      any(f.check == "A.cons.partition" and f.hit and "PD-L1" in f.item for f in fs) and g["level"] == 3)
fs, g = audit("round2/retracted_sbrt_lancetoncol2021.json")
check("SBRT Lancet Oncol: landmark CIs below Greenwood floor (KM stated, variance inferred) -> level 2",
      sum(f.check == "A.km.greenwood_floor" and f.hit for f in fs) >= 4 and g["level"] == 2)
for c in ["control_opera_nejm2017", "control_rodenhuis_nejm2003", "control_keynote826_jamaoncol2026", "control_cunningham_jamaoncol2026"]:
    fs, g = audit(f"round2/{c}.json")
    check(f"{c}: level 0", g["level"] == 0)

# count outcomes (handbook Part II)
import test_count_outcomes  # noqa: E402
for name, ok in test_count_outcomes.results():
    check(name, ok)

print(f"\n{fails} failure(s)")
sys.exit(1 if fails else 0)
