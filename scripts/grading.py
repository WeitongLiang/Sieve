"""Paper priority is the maximum of constraint, audit-test and consistency levels."""
from consistency_grading import assess
from collections import Counter

CONSTRAINT = ("A.cox.information", "A.logistic.precision", "A.count_outcome.precision",
              "A.count_outcome.var_floor", "A.count_outcome.var_ceiling", "A.count_outcome.joint",
              "A.hr.point_outside_ci", "A.hr.log_symmetry", "A.hr.multi_level",
              "A.km.median_vs_landmark", "A.t1.bounded_sd")
TEST = ("B.t1.variable", "B.t1.balance", "B.t1.similarity", "B.forest.similarity", "B.binary.conditional",
        "B.binary.rare", "B.count_outcome.variance", "B.count_outcome.maximum",
        "B.count_outcome.occupancy", "C.cox.simulation", "C.censor.reverse_km")

STRONG_P, WEAK_P, NOTE_P = 1e-3, 1e-2, 5e-2


def classify(f) -> str:
    if (f.check.startswith("info.cons.") or
        (f.check.startswith("A.") and not f.check.startswith(CONSTRAINT)
         and f.check != "A.count_outcome")):
        return "consistency"
    if f.tier == "info" or f.status in ("not_applicable", "info", "error"):
        return "info"
    if f.check.startswith(CONSTRAINT):
        return "constraint"
    if f.check.startswith(TEST):
        return "test"
    if f.tier == "A":
        return "consistency"
    return "info"


def grade(findings: list) -> dict:
    for f in findings:
        f.category = classify(f)
    cons = [f for f in findings if f.category == "constraint" and f.status == "infeasible"]
    strong = [f for f in cons if (f.severity or "weak") == "strong"]
    weak = [f for f in cons if (f.severity or "weak") != "strong"]
    tests = [f for f in findings if f.category == "test" and f.p_value is not None]
    m = len(tests)
    p_min = min((f.p_value for f in tests), default=None)
    hits = lambda lo, hi: [f for f in tests if lo <= f.p_value < hi]
    incons = [f for f in findings if f.category == "consistency" and f.status == "infeasible"]
    tp = lambda f: f"test p = {f.p_value:.2g}: {f.item} ({f.check})"

    summary = assess([f for f in findings if f.category == "consistency"])
    ran = Counter(f.category for f in findings if f.category != "info"
                  and f.status in ("not_excluded", "infeasible", "implausible", "flag"))
    reasons = []
    for level, lo, hi, violations in [(3,0,STRONG_P,strong), (2,STRONG_P,WEAK_P,weak), (1,WEAK_P,NOTE_P,[])]:
        reasons.extend(f"{f.severity or 'weak'} constraint violation: {f.item} ({f.check})" for f in violations)
        reasons.extend(tp(f) for f in hits(lo,hi))
        count = summary["consistency_counts"][f"C{level}"]
        if count:
            reasons.append(f"C{level} on {count} consistency " + ("row" if count==1 else "rows"))
            if level == 2:
                for f in incons:
                    pattern = f.review.get("hr_pattern", {})
                    if f.severity == "C2" and pattern.get("isolated_flag"):
                        reasons.append(f"{f.item} is the only asymmetric HR interval among "
                                       f"{pattern['checked']} comparable rows in {pattern['table']}")
                reasons.extend(f"{r['table']} ({r['family']}) has {r['failed']}/{r['checked']} distinct conflicts"
                               for r in summary["consistency_groups"] if r["systematic"])
        if reasons:
            break
    else:
        level = 0 if ran else None
        reasons.append("no signal among completed checks" if ran else "no evaluable checks")
    skipped = Counter(f.check for f in findings if f.status == "not_applicable")
    return {**summary, "level": level, "reasons": reasons,
            "strong_constraints": len(strong), "weak_constraints": len(weak),
            "tests_run": m, "min_p": p_min,
            "tests_below_0.05": len(hits(0, NOTE_P)),
            "consistency_items": len(incons),
            "checks_run": dict(ran), "checks_skipped": dict(skipped),
            "meaning": "priority for human reading; thresholds provisional; not a probability of misconduct"}
