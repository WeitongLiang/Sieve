"""Regression tests: the report's worked examples, the kept checks, grading.

    python tests/run_tests.py
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import numpy as np  # noqa: E402

import baseline_table_check as BT  # noqa: E402
import censor_grid  # noqa: E402
import consistency_check as CC  # noqa: E402
import cox_gap  # noqa: E402
import forest_local  # noqa: E402
import hr_checks  # noqa: E402
import km_checks  # noqa: E402
import outcome_models as OM  # noqa: E402
import run_audit  # noqa: E402
from common import Finding  # noqa: E402
from grading import grade  # noqa: E402

FAILS = []


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        FAILS.append(name)


def case(path):
    return json.load(open(os.path.join(HERE, "cases", path), encoding="utf-8-sig"))


def hits(fs, key):
    return [f for f in fs if f.check == key and f.hit]


# ------------------------------------------------------------ report, section 1
f = OM.baseline_balance([[122, 130], [255, 269], [144, 120], [12, 11]], [533, 530], "NIAGARA smoking")
check("1.4 NIAGARA smoking: Q = 2.845, p_close = 0.583",
      abs(f.details["Q"] - 2.845) < 1e-3 and abs(f.p_value - 0.583) < 1e-3)
fs = BT.run({"n": [100, 100], "variables": [
    {"name": "Age", "type": "continuous", "values": [{"mean": "63", "sd": "8"}, {"mean": "63", "sd": "8"}]}]})
p = [x for x in fs if x.check == "B.t1.variable"][0].p_value
check("1.1 identical printed means (63 (8) vs 63 (8)): rounding keeps p well above 0.05", p > 0.5)
fs = BT.run({"n": [50, 50], "variables": [
    {"name": "Age", "type": "continuous", "bounds": [18, 30],
     "values": [{"mean": "24.0", "sd": "9.0"}, {"mean": "24.0", "sd": "5.0"}]}]})
b = hits(fs, "A.t1.bounded_sd")
check("Bhatia-Davis: SD 9.0 in [18, 30] with mean 24 is impossible (strong); 5.0 is fine",
      len(b) == 1 and b[0].severity == "strong")

# Proschan & Shaw (2020) dog example: 8 variables, L2 = 0.2556
check("1.1 L2 reproduces Proschan-Shaw: independence ~1e-5, rho 0.9 -> 0.0055, perfect correlation ~0.14",
      abs(BT.l2_lower_tail(0.2556, 8, 1, 0) - 1.0e-5) < 2e-7
      and abs(BT.l2_lower_tail(0.2556, 8, 1, 0.9) - 0.0055) < 5e-5
      and abs(BT.l2_lower_tail(0.2556, 8, 1, 1.0) - 0.1419) < 5e-4)
tace = case("round2/retracted_tace_rfa_jama2008.json")
s = [x for x in BT.run(tace["baseline"]) if x.check == "B.t1.similarity"][0]
check("1.1 TACE: L2 = 2.389 over 11 variables, p = 4.6e-4 at rho 0.75, 5.9e-8 under independence (descriptive)",
      abs(s.details["L2"] - 2.389) < 1e-3 and abs(s.p_value - 4.61e-4) < 5e-6
      and abs(s.details["p_independent"] - 5.94e-8) < 1e-9 and s.details["rho_assumed"] == 0.75)
tbl = {"n": [60, 60], "variables": [
    {"name": "Weight, kg", "type": "continuous", "values": [{"mean": "70.1", "sd": "9.0"}, {"mean": "70.2", "sd": "9.1"}]},
    {"name": "BMI", "type": "continuous", "values": [{"mean": "24.1", "sd": "3.0"}, {"mean": "24.1", "sd": "3.0"}]},
    {"name": "Age", "type": "continuous", "stratified": True, "values": [{"mean": "60.0", "sd": "8.0"}, {"mean": "60.0", "sd": "8.0"}]},
    {"name": "SBP", "type": "continuous", "values": [{"mean": "131", "sd": "15"}, {"mean": "132", "sd": "15"}]},
    {"name": "eGFR", "type": "continuous", "duplicate_of": "Creatinine", "values": [{"mean": "80", "sd": "15"}, {"mean": "80", "sd": "15"}]}]}
s = [x for x in BT.run(tbl) if x.check == "B.t1.similarity"][0]
check("1.1 L2 drops BMI beside weight, a declared duplicate and a stratification variable",
      s.details["variables"] == ["Weight, kg", "SBP"] and len(s.details["excluded_derived"]) == 2)

# ------------------------------------------------------------ report, section 2
arg = dict(label="arginine OS", hr="0.53", lo="0.30", hi="0.93", events_arm1=17, events_arm0=6)
r = cox_gap.direct_information(dict(arg, hr_model="cox"), None, 0)
check("2.5 arginine: printed I = 12.00, bound D1D0/D = 4.43 (Cox stated)",
      abs(r["info"] - 12.00) < 0.01 and abs(r["cap"] - 4.43) < 0.01 and r["above_cap"])
r = cox_gap.direct_information(arg, None, 0)
check("2.5 arginine without a stated model: D/4 = 5.75 still exceeded (widest reading 11.55)",
      r["bound"] == "D/4" and r["above_cap"] and abs(r["info_widest"] - 11.55) < 0.01)
r = cox_gap.direct_information(dict(hr="0.68", lo="0.56", hi="0.82", events_arm1=187, events_arm0=246,
                                    hr_model="cox", stratified=True), None, 0)
check("2.5 NIAGARA EFS: I = 105.65 just below 106.24, not a violation",
      abs(r["info"] - 105.65) < 0.01 and abs(r["cap"] - 106.24) < 0.01 and not r["above_cap"])
r = cox_gap.direct_information(dict(hr="0.69", lo="0.51", hi="0.95", events_arm1=83, events_arm0=85,
                                    hr_model="cox"), None, 0)
check("2.5 Zhu OS: I = 39.71 below 41.99", abs(r["info"] - 39.71) < 0.02 and not r["above_cap"])
fs = cox_gap.findings(dict(arg, n_arm1=37, n_arm0=36), {}, np.random.default_rng(6), 199)
check("2.5 arginine simulation: both tails 1/(B+1)",
      any(x.check == "C.cox.simulation" and x.status == "flag" and abs(x.p_value - 0.005) < 1e-9 for x in fs))
check("2.5 arginine information violation is strong (ratio >= 1.25)",
      any(x.check == "A.cox.information" and x.severity == "strong" for x in fs))
rows = [dict(partition="Liver", subgroup="No", hr="0.42", lo="0.29", hi="0.62"),
        dict(partition="Liver", subgroup="Yes", hr="0.40", lo="0.10", hi="1.55")]
q, pm = forest_local.local(rows)
qr, pr = forest_local.local_rounded(rows)
check("2.9 LungTIME liver pair: p_left = 0.0536 printed, 0.0820 at the least favourable rounding",
      abs(pm - 0.0536) < 5e-4 and abs(pr - 0.0820) < 5e-4)
pd = [dict(hr=h, lo=l, hi=u) for h, l, u in
      [("0.35", "0.19", "0.50"), ("0.53", "0.41", "0.72"), ("0.46", "0.23", "0.95"), ("0.53", "0.17", "1.70")]]
check("2.10 PD-L1 rows: Q = 2.153, lower tail 0.459 (printed digits, all four rows)",
      abs(forest_local.local(pd)[0] - 2.153) < 1e-3 and abs(forest_local.local(pd)[1] - 0.459) < 1e-3)
check("2.10 rows 0.35 (0.19-0.50) and 0.53 (0.41-0.72) are not log-symmetric: excluded from Q",
      [hr_checks.log_wald_ok(x) for x in pd] == [False, False, True, True])
ep = [e for e in case("round2/retracted_lungtime_natmed2025.json")["endpoints"] if e["name"] == "PFS"][0]
check("2.10 PD-L1 events add to 173, overall 172 -> consistency item",
      len(hits(forest_local.findings(ep), "A.forest.event_sum")) == 1)
arms = case("checkmate816.json")["endpoints"][0]["arms"]
v, d = censor_grid.censor_test(arms, 499, 33)
at24 = [next(z for z in t if z["time"] == 24) for t in d["bounds"]]
check("2.15 CheckMate 816: Q_C = 0.831; 24-month censor ranges 44-53 and 36-51 (rounding-aware)",
      abs(v["Q"] - 0.8312) < 1e-3 and [(x["adjacent_lo"], x["adjacent_hi"]) for x in at24] == [(44, 53), (36, 51)])
nia = case("niagara.json")["endpoints"][1]["arms"]
check("2.16 NIAGARA OS: Q_C = 6.264", abs(censor_grid.censor_test(nia, 199, 8)[0]["Q"] - 6.2636) < 1e-3)

# ------------------------------------------------------------ report, sections 3-5
f = OM.binary_precision(dict(a=130, n1=4012, b=94, n0=3995, est="1.47", lo="1.09", hi="1.97", model="logistic"))
check("3.2 PARAMEDIC2: s_min 0.1373 < reported 0.1510, not a violation",
      abs(f.details["minimum_se"] - 0.1373) < 1e-4 and abs(f.details["se"] - 0.1510) < 1e-4 and not f.hit)
f = OM.binary_precision(dict(a=10, n1=50, b=20, n0=50, est="0.40", lo="0.30", hi="0.55", model="logistic"))
check("3.1 logistic interval far narrower than the cells allow -> strong", f.hit and f.severity == "strong")
f = OM.binary_partition({"strata": [dict(a=29, n1=128, b=3, n0=127), dict(a=14, n1=51, b=1, n0=52)]})
check("3.4 CheckMate 816 pCR by sex: support 28-32, centrality 0.4173, heterogeneity 1",
      f.details["support"] == [28, 32] and abs(f.details["centrality"] - 0.4173) < 1e-4
      and abs(f.details["heterogeneity"] - 1) < 1e-12)
check("4.4 FAST: 186 patients, 327 falls, 164 fallers is the first count with upper tail < 0.01",
      OM.occupancy(186, 327, 163) >= 0.01 and abs(OM.occupancy(186, 327, 164) - 0.00947) < 1e-4)
fs = CC.run({"tests": [{"label": "PREVENT-PE SAE", "type": "fisher", "table": [[5, 4026], [10, 4038]], "p": "0.30"}]})
check("5.2 PREVENT-PE: stated Fisher p 0.30 reproduced, no item", not any(x.hit for x in fs))
fs = CC.run({"tests": [{"label": "PREVENT-PE SAE", "type": "fisher", "table": [[5, 4026], [10, 4038]], "p": "0.20"}]})
check("5.2 PREVENT-PE: Pearson's 0.20 printed under a stated Fisher test -> consistency item",
      len(hits(fs, "A.cons.test_p")) == 1)
fs = CC.run({"counts": [{"label": "NIAGARA OS deaths", "num": 136, "den": 553, "pct": "25.5"}]})
check("5.3 NIAGARA 136/553 printed as 25.5% -> consistency item", len(hits(fs, "A.cons.pct")) == 1)

# ------------------------------------------------------------ kept checks
fs = hr_checks.check_row(dict(label="VART angina", hr="1.0", lo="0.1", hi="0.7"))
check("HR 1.0 outside (0.1, 0.7) -> strong constraint", hits(fs, "A.hr.point_outside_ci")[0].severity == "strong")
fs = hr_checks.check_row(dict(label="x", hr="0.35", lo="0.19", hi="0.50", ci_method="wald"))
check("stated Wald, asymmetric 0.35 (0.19-0.50): gap 20% of half-width after rounding -> weak",
      hits(fs, "A.hr.log_symmetry") and hits(fs, "A.hr.log_symmetry")[0].severity == "weak")
fs = hr_checks.check_row(dict(label="x", hr="0.35", lo="0.19", hi="0.50"))
check("same row, method unstated -> consistency item only (A.hr.form)",
      hits(fs, "A.hr.form") and not hits(fs, "A.hr.log_symmetry"))
fs = hr_checks.check_row(dict(label="x", hr="0.75", lo="0.62", hi="0.91", level=95,
                              alt_cis=[{"level": 99, "lo": "0.62", "hi": "0.91"}]))
check("same interval printed at 95% and 99% -> multi_level violation", len(hits(fs, "A.hr.multi_level")) == 1)
fs = hr_checks.check_row(dict(label="x", hr="0.69", lo="0.51", hi="0.95", p_value="0.30", p_test="wald"))
check("Wald p 0.30 for HR 0.69 (0.51-0.95) -> consistency item", len(hits(fs, "A.hr.p_value")) == 1)
r = cox_gap.direct_information(dict(hr="0.53", lo="0.41", hi="0.72", events_total=54), None, 0)
check("one-sided D/4 bound for a non-symmetric interval: LungTIME PD-L1 1-49% (ratio > 3)",
      r["status"] == "one_sided" and r["above_cap"] and r["info_ratio"] > 3)
fs = km_checks.check_arm({"arm": "A", "median": {"value": "reached", "by": 24},
                          "landmarks": [{"t": 24, "S": "66.67"}]}, "OS")
check("median reached by 24 months with S(24) = 66.67% -> strong", hits(fs, "A.km.median_vs_landmark")[0].severity == "strong")
fs = km_checks.check_arm({"arm": "A", "median": {"value": "11.0"}, "landmarks": [{"t": 12, "S": "51.0"}]}, "PFS")
check("median 11.0 with S(12) = 51.0% -> weak (1 point)", hits(fs, "A.km.median_vs_landmark")[0].severity == "weak")
fs = km_checks.check_arm({"arm": "A", "time_varying_group": True,
                          "risk_table": {"times": [0, 3, 6], "at_risk": [21, 16, 24]}}, "RFS")
check("time-varying groups: rising risk counts are not flagged", not any(x.hit for x in fs))

# ------------------------------------------------------------ grading
def F(check_, status="fail", severity=None, p=None, tier=None):
    tier = tier or check_[0]
    return Finding(check_, tier, status, "x", "", severity=severity, p_value=p)


check("grading: one strong constraint -> 3", grade([F("A.cox.information", severity="strong")])["level"] == 3)
check("grading: one weak constraint -> 2", grade([F("A.cox.information", severity="weak")])["level"] == 2)
check("grading: test p < 1e-3 -> 3", grade([F("B.t1.variable", "flag", p=1e-4)])["level"] == 3)
check("grading: no correction across tests: p 1e-4 among 20 tests stays level 3",
      grade([F("B.t1.variable", "flag", p=1e-4)] + [F("B.t1.variable", "pass", p=0.5)] * 19)["level"] == 3)
check("grading: test p 0.005 -> 2, p 0.03 -> 1",
      grade([F("B.forest.similarity", "flag", p=0.005)])["level"] == 2
      and grade([F("B.forest.similarity", "pass", p=0.03)])["level"] == 1)
check("grading: 30 copies of the same discrepancy stay at 1", grade([F("A.cons.pct")] * 30)["level"] == 1)
check("grading: Cox simulation and Q_C are tests (p 0.0005 -> 3, p 0.03 -> 1)",
      grade([F("C.cox.simulation", "flag", p=0.0005)])["level"] == 3
      and grade([F("C.censor.reverse_km", "flag", p=0.03)])["level"] == 1)
check("grading: B.t1.similarity is a test", grade([F("B.t1.similarity", "flag", p=1e-4)])["level"] == 3)
check("grading: skipped checks do not count", grade([F("A.cox.information", "not_applicable", tier="info")])["level"] is None)

# ------------------------------------------------------------ cases
levels = {}
for sub in ("", "careful", "round2"):
    folder = os.path.join(HERE, "cases", sub)
    for name in sorted(os.listdir(folder)):
        if name.endswith(".json") and not name.endswith(".findings.json"):
            ext = case(os.path.join(sub, name))
            levels[os.path.join(sub, name).replace(os.sep, "/")] = run_audit.evaluate(ext, mc=99, bootstrap=199)[1]["level"]
controls = {k: v for k, v in levels.items() if "control" in k or k in
            ("niagara.json", "checkmate816.json", "careful/PMC6506578.json", "careful/PMC7734005.json")}
check("controls never reach level 2: " + ", ".join(f"{k}={v}" for k, v in controls.items() if v and v >= 2),
      all((v or 0) <= 1 for v in controls.values()))
for k in ("round2/retracted_arginine_jcrco2013.json", "round2/retracted_cooperate_lancet2003.json",
          "round2/retracted_lungtime_natmed2025.json", "round2/retracted_vart_hypertensres2011.json",
          "careful/PMC9526592.json"):
    check(f"{k}: level 3", levels.get(k) == 3)
check("round2/retracted_tace_rfa_jama2008.json: level 3 (L2 similarity p = 4.6e-4 at rho 0.75)",
      levels.get("round2/retracted_tace_rfa_jama2008.json") == 3)

print(f"\n{len(FAILS)} failure(s)")
sys.exit(1 if FAILS else 0)
