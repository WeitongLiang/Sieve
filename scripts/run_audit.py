"""Run every applicable check on one paper's extraction JSON and grade it.

    python run_audit.py extraction.json [--out findings.json] [--report report.md]

The extraction follows schema/extraction.schema.json. Sections that are
absent are simply skipped and reported as not covered: passing checks is not
validation, so the report always states coverage.

Verdicts: Tier A findings are "infeasible" / "not_excluded" / "cannot_determine"
(never "pass"); each infeasible finding carries a premise: "none" (T1),
"stated" (T1c, a convention the paper states) or "inferred" (a convention we
inferred; graded below Tier 1).

Grading (see SKILL.md, section "Risk levels"; thresholds are provisional and
must be calibrated on known-error and clean corpora). "T1 item" = distinct
item with an outcome-level Tier-A infeasibility whose premise is none/stated.
  L3  >=2 T1 items, or
      1 T1 item plus Bonferroni Tier-B p < 1e-4, or
      1 T1 item plus soft signals on >=2 other items (Tier-C flags, manual
      review flags, or infeasibilities that rest on an inferred premise)
  L2  exactly 1 T1 item, or Bonferroni Tier-B p < 1e-3, or >=1 item that is
      infeasible only under an inferred premise
  L1  arithmetic/typo-like failures (any number) or Tier-C flags only:
      honest reporting errors are common and are not an integrity signal
Levels are NOT calibrated (grade()["calibrated"] = False): run
calibrate.py on many papers and set thresholds from observed base rates.
  L0  nothing triggered (with coverage stated)
"Outcome-level" = A.hr_ci, A.km, A.design, A.rt_info, A.count_outcome;
arithmetic = A.cons, A.t1.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict

import baseline_table_check
import consistency_check
import count_outcome_check
import design_check
import hr_ci_check
import km_summary_check
import rarity_tests
import risk_table_info_bound
from common import Finding

OUTCOME_PREFIXES = ("A.hr_ci", "A.km", "A.design", "A.counts", "A.rt_info", "A.count_outcome")
ARITH_PREFIXES = ("A.cons", "A.t1")


def run_all(ext: dict) -> list[Finding]:
    out: list[Finding] = []
    for ep in ext.get("endpoints", []):
        rows = ep.get("hr_rows", [])
        for r in rows:
            r.setdefault("label", f"{ep['name']} / {r.get('subgroup', '?')}")
            out += hr_ci_check.check_row(r)
        for arm in ep.get("arms", []):
            out += km_summary_check.check_arm(arm, ep["name"])
        spec = _rt_info_spec(ep)
        if spec:
            out += risk_table_info_bound.check(spec)
        parts = defaultdict(list)
        for r in rows:
            if r.get("partition") and r.get("partition").lower() != "overall":
                parts[r["partition"]].append(r)
        for p, prow in parts.items():
            if len(prow) >= 2:
                out.append(rarity_tests.subgroup_underdispersion(f"{ep['name']} / {p}", prow))
    out += km_summary_check.nested_endpoints(ext.get("endpoints", []))
    for co in ext.get("count_outcomes", []):
        out += count_outcome_check.run(co)
    if ext.get("consistency"):
        out += consistency_check.run(ext["consistency"])
    rar = ext.get("rarity", {})
    for rc in rar.get("rare_counts", []):
        out.append(rarity_tests.rare_count(**rc))
    if rar.get("baseline"):   # legacy v0 format
        out += rarity_tests.carlisle_baseline("Table 1", rar["baseline"])
    if ext.get("baseline"):
        out += baseline_table_check.run(ext["baseline"])
    for b in ext.get("baselines", []):      # several independent tables (e.g. by sex)
        fs = baseline_table_check.run(b)
        for f in fs:
            f.item = f"[{b.get('label', '?')}] {f.item}"
        out += fs
    for d in ext.get("design", []):
        out += design_check.run(d)
    for m in ext.get("manual_review", []):   # findings written by the AI from checklists
        out.append(Finding(check=f"C.manual.{m.get('module', 'other')}", tier="C",
                           status=m.get("status", "flag"), item=m.get("item", "?"),
                           message=m.get("finding", ""), source=m.get("source")))
    return out


def union_over_readings(base: list[Finding], variants: list[list[Finding]]) -> list[Finding]:
    """No-false-conviction rule for ambiguous extractions: a finding stands
    only if the same check on the same item is a hit under every reading; a
    Tier-B p value becomes the maximum over readings."""
    if not variants:
        return base
    keyed = [{(f.check, f.item): f for f in fs} for fs in variants]
    for f in base:
        alts = [k.get((f.check, f.item)) for k in keyed]
        if f.tier == "B" and f.p_value is not None:
            ps = [a.p_value for a in alts if a is not None and a.p_value is not None]
            if len(ps) == len(alts):
                f.p_value = max([f.p_value] + ps)
        if f.hit and not all(a is not None and a.hit for a in alts):
            f.status = "not_excluded"
            f.message += " [not excluded under an alternative reading of the paper]"
    return base


def _rt_info_spec(ep):
    """Build a risk-table information-bound spec when an endpoint has an
    overall HR row with arm events and two arms with aligned risk tables."""
    arms = [a for a in ep.get("arms", []) if (a.get("risk_table") or {}).get("at_risk")]
    overall = [r for r in ep.get("hr_rows", [])
               if (r.get("partition") or "").lower() == "overall"
               and r.get("events_arm1") is not None and r.get("events_arm0") is not None]
    if len(arms) != 2 or not overall:
        return None
    exp = [a for a in arms if a.get("role") == "experimental"] or [arms[0]]
    ctl = [a for a in arms if a is not exp[0]]
    t1, t0 = exp[0]["risk_table"], ctl[0]["risk_table"]
    if t1["times"] != t0["times"]:
        return None
    r = overall[0]
    return {"label": f"{r['label']} (risk-table bound)", "hr": r["hr"], "lo": r["lo"],
            "hi": r["hi"], "level": r.get("level", 95), "events_arm1": r["events_arm1"],
            "events_arm0": r["events_arm0"], "stratified": r.get("stratified", False),
            "covariates": r.get("covariates", False), "ci_method": r.get("ci_method", "unknown"),
            "times": t1["times"], "at_risk_arm1": t1["at_risk"], "at_risk_arm0": t0["at_risk"],
            "source": r.get("source")}


def grade(findings: list[Finding]) -> dict:
    inf_outcome = [f for f in findings if f.tier == "A" and f.status == "infeasible"
                   and f.check.startswith(OUTCOME_PREFIXES)]
    def _key(f):
        # a risk table beyond the stated maximum follow-up contradicts ONE stated
        # number; both arms of the curve showing it are one item, not two
        if f.check in ("A.km.risk_beyond_followup",) and " / " in f.item:
            return "KM: " + f.item.rsplit(" / ", 1)[0]
        return f.item
    outcome_items = {_key(f) for f in inf_outcome if f.premise in ("none", "stated")}
    inferred_items = {_key(f) for f in inf_outcome if f.premise == "inferred"} - outcome_items
    cons_fails = [f for f in findings if f.tier == "A" and f.status == "infeasible"
                  and f.check.startswith(ARITH_PREFIXES)]
    undetermined = [f for f in findings if f.status == "cannot_determine"]
    bps = [f.p_value for f in findings if f.tier == "B" and f.p_value is not None]
    p_bonf = min(1.0, len(bps) * min(bps)) if bps else None
    c_flags = sorted({f.item for f in findings if f.tier == "C" and f.status == "flag"})
    # many arithmetic failures at a high rate are a pattern, not a typo
    arith_all = [f for f in findings if f.tier == "A" and f.check.startswith(ARITH_PREFIXES)
                 and f.status in ("not_excluded", "infeasible")]
    rate = len(cons_fails) / len(arith_all) if arith_all else 0.0
    if len(cons_fails) >= 5 and rate >= 0.2:
        c_flags = sorted(set(c_flags) | {"systematic reporting inconsistency"})
    soft_items = set(c_flags) | inferred_items
    nA = len(outcome_items)
    reasons = []
    if nA >= 2:
        level = 3; reasons.append(f"{nA} distinct items are infeasible at outcome level (T1/T1c)")
    elif nA == 1 and p_bonf is not None and p_bonf < 1e-4:
        level = 3; reasons.append("1 T1 item plus Tier-B Bonferroni p < 1e-4")
    elif nA == 1 and len(soft_items - outcome_items) >= 2:
        level = 3; reasons.append("1 T1 item plus soft / inferred-premise signals on >=2 other items")
    elif nA == 1:
        level = 2; reasons.append("1 item is infeasible at outcome level (T1/T1c)")
    elif p_bonf is not None and p_bonf < 1e-3:
        level = 2; reasons.append(f"Tier-B Bonferroni p = {p_bonf:.2g}")
    elif inferred_items:
        level = 2; reasons.append(f"{len(inferred_items)} item(s) infeasible only under an "
                                  "inferred premise (conditional Tier 1, premise not stated)")
    elif cons_fails or c_flags:
        level = 1; reasons.append(f"{len(cons_fails)} arithmetic failure(s), "
                                  f"soft flags on {len(c_flags)} item(s)")
    else:
        level = 0; reasons.append("nothing found infeasible or implausible by the applicable checks")
    if inferred_items and level >= 2 and not reasons[-1].startswith(str(len(inferred_items))):
        reasons.append(f"also {len(inferred_items)} item(s) infeasible under an inferred premise")
    by_check = defaultdict(lambda: {"run": 0, "not_applicable": 0})
    for f in findings:
        key = f.check.split(".")[0] + "." + (f.check.split(".")[1] if "." in f.check else "")
        by_check[key]["not_applicable" if f.status == "not_applicable" else "run"] += 1
    return {"level": level, "calibrated": False,
            "level_meaning": "priority for human review (provisional thresholds); "
                             "not a probability of misconduct",
            "axes": {"reporting_errors": len(cons_fails),
                     "reporting_error_rate": round(rate, 3),
                     "outcome_incompatible_items": nA,
                     "inferred_premise_items": len(inferred_items),
                     "cannot_determine": len(undetermined),
                     "rarity_bonferroni_p": p_bonf,
                     "soft_flag_items": len(c_flags)},
            "reasons": reasons,
            "outcome_tierA_items": sorted(outcome_items),
            "inferred_premise_items": sorted(inferred_items),
            "n_consistency_fail": len(cons_fails), "tierB_bonferroni_p": p_bonf,
            "n_tierC_flags": len(c_flags), "coverage": dict(by_check)}


LEVEL_TEXT = {3: "Level 3 - prioritise for human verification",
              2: "Level 2 - human check of the flagged items",
              1: "Level 1 - probable reporting/typographical issue",
              0: "Level 0 - no issue detected by applicable checks"}


def report_md(ext: dict, findings: list[Finding], g: dict) -> str:
    p = ext.get("paper", {})
    L = [f"# Outcome audit: {p.get('id', '?')}", "",
         f"{p.get('citation', '')}", "",
         f"**{LEVEL_TEXT[g['level']]}** (provisional, uncalibrated). " + "; ".join(g["reasons"]) + ".", "",
         f"Axes: reporting errors {g['axes']['reporting_errors']}, outcome-incompatible items "
         f"{g['axes']['outcome_incompatible_items']} (plus {g['axes']['inferred_premise_items']} "
         f"under an inferred premise), rarity p (Bonferroni) "
         f"{g['axes']['rarity_bonferroni_p']}, soft-flag items {g['axes']['soft_flag_items']}.", "",
         "Wording rule: findings state incompatibility with the *stated analysis "
         "conventions*; they do not establish error, misconduct or fabrication. "
         "Verdicts are infeasible / not excluded / cannot be determined: nothing is "
         "ever 'passed'.", "",
         "Evidence labels: T1 = infeasible under every standard convention; T1c = "
         "infeasible given a convention the paper states; T1c-inferred = given a "
         "convention we inferred (not stated: weaker); T3 = implausible under an "
         "explicit null (max-p over rounding); soft = uncalibrated signal.", ""]
    shown = [f for f in findings if f.hit or f.status == "cannot_determine"]
    if shown:
        L += ["| Evidence | Verdict | Check | Item | Finding | Margin / p |",
              "|---|---|---|---|---|---|"]
        order = {"T1": 0, "T1c": 1, "T1c-inferred": 2, "T3": 3, "soft": 4}
        for f in sorted(shown, key=lambda f: (order.get(f.evidence, 9), f.check)):
            mp = (f"{f.margin:.4g}" if f.margin is not None else
                  (f"p={f.p_value:.3g}" if f.p_value is not None else ""))
            L.append(f"| {f.evidence} | {f.status} | {f.check} | {f.item} | "
                     f"{f.message.replace('|', '/')} | {mp} |")
        L.append("")
    L += ["## Coverage", ""]
    for k, v in sorted(g["coverage"].items()):
        L.append(f"- {k}: {v['run']} run, {v['not_applicable']} not applicable")
    L += ["", "## Assumptions and premises behind the findings", ""]
    seen = set()
    for f in shown:
        for a in f.assumptions:
            if a not in seen:
                seen.add(a); L.append(f"- {a}")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    ap.add_argument("--out")
    ap.add_argument("--report")
    ap.add_argument("--variants", nargs="*", default=[],
                    help="alternative extractions (ambiguous readings); findings must hold under all")
    a = ap.parse_args(argv)
    ext = json.load(open(a.json, encoding="utf-8"))
    fs = run_all(ext)
    fs = union_over_readings(fs, [run_all(json.load(open(v, encoding="utf-8"))) for v in a.variants])
    g = grade(fs)
    res = {"paper": ext.get("paper"), "grade": g, "findings": [f.to_dict() for f in fs]}
    txt = json.dumps(res, indent=2, ensure_ascii=False)
    if a.out:
        open(a.out, "w", encoding="utf-8").write(txt)
    if a.report:
        open(a.report, "w", encoding="utf-8").write(report_md(ext, fs, g))
    print(json.dumps({"level": g["level"], "reasons": g["reasons"],
                      "outcome_tierA_items": g["outcome_tierA_items"]}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
