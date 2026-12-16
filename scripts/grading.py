"""Classify every finding and assign the paper level.

  constraint   a reported statistic lies outside a bound derived from the
               reported counts (report sections 2.2, 3.1, 4.1-4.2, and the
               HR / KM constraints kept from earlier versions). Each violation
               is "strong" or "weak" by its size (the module states the rule).
  test         a p value under an explicit null: Table 1 (1.1, 1.3), Cox
               simulation (2.3-2.4), subgroup similarity (2.7), censoring
               intensity Q_C (2.14), Zelen allocation (3.3), distinct
               recipients (4.3). Each p is evidence on its own: no correction
               across the tests of a paper. The report lists how many tests ran.
  consistency  printed numbers that disagree with each other (percentages,
               sums, cross-references, recomputed crude statistics). Typos
               are common and are not decisive: never above level 1.

Level
  3  any strong constraint violation, or any test with p < 1e-3
  2  any weak constraint violation, or any test with 1e-3 <= p < 0.01
  1  consistency items, or any test with 0.01 <= p < 0.05
  0  none of the above (including papers where every check was skipped)
Checks that could not run are skipped and do not affect the level.
"""
from __future__ import annotations

from collections import Counter

CONSTRAINT = ("A.cox.information", "A.logistic.precision", "A.count_outcome.precision",
              "A.count_outcome.var_floor", "A.count_outcome.var_ceiling", "A.count_outcome.joint",
              "A.hr.point_outside_ci", "A.hr.log_symmetry", "A.hr.multi_level",
              "A.km.median_vs_landmark", "A.t1.bounded_sd")
TEST = ("B.t1.variable", "B.t1.balance", "B.t1.similarity", "B.forest.similarity", "B.binary.conditional",
        "B.count_outcome.occupancy", "C.cox.simulation", "C.censor.reverse_km")

STRONG_P, WEAK_P, NOTE_P = 1e-3, 1e-2, 5e-2


def classify(f) -> str:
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

    reasons = []
    if strong or hits(0, STRONG_P):
        level = 3
        reasons += [f"strong constraint violation: {f.item} ({f.check})" for f in strong]
        reasons += [tp(f) for f in hits(0, STRONG_P)]
    elif weak or hits(STRONG_P, WEAK_P):
        level = 2
        reasons += [f"weak constraint violation: {f.item} ({f.check})" for f in weak]
        reasons += [tp(f) for f in hits(STRONG_P, WEAK_P)]
    elif incons or hits(WEAK_P, NOTE_P):
        level = 1
        if incons:
            reasons.append(f"{len(incons)} consistency item(s) (not decisive)")
        reasons += [tp(f) for f in hits(WEAK_P, NOTE_P)]
    else:
        level = 0
        reasons.append("no constraint violation, no test p < 0.05, no consistency item")
    ran = Counter(f.category for f in findings if f.category != "info")
    skipped = Counter(f.check for f in findings if f.status == "not_applicable")
    return {"level": level, "reasons": reasons,
            "strong_constraints": len(strong), "weak_constraints": len(weak),
            "tests_run": m, "min_p": p_min,
            "tests_below_0.05": len(hits(0, NOTE_P)),
            "consistency_items": len(incons),
            "checks_run": dict(ran), "checks_skipped": dict(skipped),
            "meaning": "priority for human reading; thresholds provisional; not a probability of misconduct"}
