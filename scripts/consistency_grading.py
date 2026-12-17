"""Attach extraction context, then grade discrepancies after reconciling readings."""
from collections import Counter, defaultdict
from itertools import combinations

# Review thresholds, not significance levels.
HR_MIN_ROWS = 5
HR_MIN_GAP = 0.25


def bind(findings, row, default_table=None):
    """Carry provenance even for successful and unevaluable comparisons."""
    for f in findings:
        if not f.check.startswith(("A.", "info.cons.")):
            continue
        f.source = f.source or row.get("source") or default_table
        meta = f.review
        meta["table"] = row.get("table_id") or default_table or f.source
        for field in ("issue_id", "primary", "verified", "independent_group", "impact", "justification"):
            if field in row:
                meta[field] = row[field]
        if f.check in ("A.cons.test_p", "A.cons.test_stat") and "family" not in meta:
            meta["family"] = f.check + "." + ("categorical" if row.get("table") else "continuous")
            t = row.get("table")
            if t and len(t) == 2 and all(isinstance(r,list) and len(r)==2 for r in t):
                # Swapping the two category labels gives the very same comparison.
                (a,b),(c,d) = t
                meta["cells"] = min((a,b,c,d),(b,a,d,c),(c,d,a,b),(d,c,b,a))
    return findings


def p_evidence(lo, hi, ranges, strict=False):
    """Use the entire printed cell and all admissible reconstructions."""
    low = min(a for a, b in ranges)
    high = max(b for a, b in ranges)
    below = hi < .05 or (strict and hi == .05)
    return dict(printed=[lo, hi], reconstructed=[low, high],
                reversal=(below and low > .05) or (lo > .05 and high < .05),
                extreme=(hi < .001 or (strict and hi == .001)) and low > .10)


def _impact(f):
    m = f.review
    if m.get("ambiguous"):
        return 1, "Severity depends on the reading"
    confirmed = m.get("verified") is True
    primary = m.get("primary") is True
    evidence = m.get("p_evidence", {})
    documented = confirmed and str(m.get("justification") or "").strip()
    if primary and confirmed and (evidence.get("extreme") or
                                 (documented and m.get("impact") == "severe")):
        return 3, m.get("justification") or "Verified primary p < 0.001, reconstructed p > 0.10"
    if confirmed and primary and f.check == "A.cons.cross_ref":
        return 2, "Verified primary endpoint conflict"
    if evidence.get("reversal"):
        return 2, "Significance reverses at 0.05 across the full ranges"
    if documented and m.get("impact") in ("material", "severe"):
        return 2, m["justification"]
    if f.check in ("A.cons.num_le_den", "A.cons.events_le_n", "A.cons.frequency"):
        return 1, "Count discrepancy without documented material impact"
    if f.check == "A.hr.form":
        return 1, "CI method unstated. Repetition alone does not raise the grade."
    return 1, "Individual discrepancy"


def _hr_pattern_grade(f):
    """One conspicuous exception to a common interval shape can merit review."""
    pattern = f.review.get("hr_pattern")
    if not pattern or f.review.get("ambiguous"):
        return
    n, k = pattern["checked"], pattern["asymmetric"]
    gap = pattern["fraction_of_half_width"]
    eligible = n >= HR_MIN_ROWS and k == 1 and gap >= HR_MIN_GAP
    pattern["isolated_flag"] = eligible
    explanation = (f"{k}/{n} comparable HR intervals asymmetric after rounding. "
                   f"Minimum gap {gap:.1%} of the printed log-CI half-width.")
    if f.severity == "C1" and eligible:
        f.severity = "C2"
        f.review["reason"] = f"Isolated HR discrepancy. {explanation}"
    else:
        f.review["reason"] += " " + explanation


def assess(rows):
    # A denominator requires observed successes as well as failures. Checks
    # that emit only failures cannot establish a systematic pattern.
    complete = {"A.cons.num_le_den","A.hr.form","A.hr.counts","A.cons.ratio_p","A.cons.frequency","A.cons.events_le_n",
                "A.km.events","A.km.risk_table","A.km.landmarks","A.km.nested","A.forest.event_sum",
                "A.censor.count_range","A.count_outcome.median","A.count_outcome.support",
                "A.count_outcome.mean_vs_any","A.cons.count_grim","A.cons.pct", "A.cons.grim_pct", "A.cons.partition", "A.cons.test_stat",
                "A.cons.test_p", "A.cons.ratio", "A.cons.rate", "A.cons.subset_mean",
                "A.cons.pooled_mean", "A.cons.pooled_sd", "A.cons.prop_ci", "A.cons.nnt",
                "A.cons.cross_ref", "A.t1.pct", "A.t1.level_sum", "A.t1.median_range",
                "A.hr.p_value", "A.count_outcome.rate", "A.count_outcome.crude_rr"}
    groups = defaultdict(dict)
    failures = []
    material = []
    for f in rows:
        m = f.review
        table = m.get("table") or f.source
        group = (table, m.get("family", f.check))
        unit = m.get("issue_id") or m.get("cells") or f.item
        m["family"] = group[1]
        if f.status not in ("infeasible", "not_excluded") or m.get("ambiguous"):
            eligible = False
        else:
            eligible = bool(table and f.check in complete and unit and unit != "?")
        if eligible:
            units = groups[group]
            units[unit] = units.get(unit, False) or f.hit
        if f.status != "infeasible":
            continue
        n, reason = _impact(f)
        f.severity = f"C{n}"
        m["reason"] = reason
        if f.check == "A.hr.form":
            _hr_pattern_grade(f)
        failures.append((f, group, eligible))
        # Directly verified material conflicts alone can contribute to C3.
        if n >= 2 and m.get("verified") is True and m.get("independent_group") and table:
            material.append((f, table, unit))
    systematic = []
    for (table, family), units in groups.items():
        if family == "A.hr.form":
            # An unstated interval method can explain a whole table of asymmetric CIs.
            continue
        if family == "A.cons.num_le_den":
            # A percentage is evaluated only after the numerator check passes.
            # Include those successes without adding a duplicate report row.
            for unit in groups.get((table, "A.cons.pct"), {}):
                units.setdefault(unit, False)
        k, total = sum(units.values()), len(units)
        if k >= 3 and 10*k >= 3*total:
            systematic.append((table, family))
    for f, group, eligible in failures:
        if eligible and group in systematic:
            if f.severity == "C1":
                f.severity = "C2"
                f.review["reason"] = "Systematic discrepancies in this table and family"
            else:
                f.review["reason"] += " (also systematic)"
    for (a, ta, ua), (b, tb, ub) in combinations(material, 2):
        if (ua != ub and ta != tb and a.review["independent_group"] != b.review["independent_group"]
                and (a.review.get("primary") or b.review.get("primary"))):
            for f in (a, b):
                f.severity = "C3"
                f.review["reason"] += " (independent verified conflicts including primary)"
            break
    counts = Counter(f.severity for f, _, _ in failures)
    return {"consistency_counts": {s: counts[s] for s in ("C1","C2","C3")},
            "consistency_groups": [
                dict(table=t, family=c, failed=sum(u.values()), checked=len(u),
                     systematic=(t,c) in systematic, systematic_eligible=c != "A.hr.form") for (t,c),u in groups.items()]}
