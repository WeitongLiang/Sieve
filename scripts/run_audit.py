"""Run every applicable check on one paper's extraction JSON and grade it.

    python run_audit.py extraction.json [--out findings.json] [--report report.md]
                        [--variants alt.json ...] [--mc 3999] [--bootstrap 3999]
    python run_audit.py folder/ --out results/      (batch: per-paper files + levels.csv)

Input: one extraction (see INPUT.md and schema/extraction.schema.json). Absent
sections are skipped; a skipped check neither raises nor lowers the level.

Checks, by report section (grading.py says how each one counts):
  1    baseline_table_check   continuous and categorical balance, bounded SD
  2.1-2.6  cox_gap            Cox information bound, two-scenario simulation
  2.7-2.11 forest_local       similar subgroup HRs, subgroup event sums
  2.12-2.17 censor_grid       censoring counts, censoring intensity (Q_C)
  3    consistency_check / outcome_models   logistic bound, Zelen test
  4    count_outcome_check / outcome_models  count summaries, rate ratio bound,
                              distinct recipients
  5    consistency_check      denominators, sums, crude ratios, recomputed tests
  kept hr_checks, km_checks   HR outside its CI, log symmetry, several levels,
                              KM median vs landmark, risk-table consistency
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import defaultdict

import numpy as np

import baseline_table_check
import censor_grid
import consistency_check
import count_outcome_check
import cox_gap
import forest_local
import hr_checks
import km_checks
from common import Finding
from grading import grade


def _rng(*key):
    token = json.dumps(key, sort_keys=True, default=str).encode()
    return np.random.default_rng(int.from_bytes(hashlib.sha256(token).digest()[:8], "big"))


def run_all(ext: dict, mc: int = 3999, bootstrap: int = 3999, seed: int = 736890) -> list[Finding]:
    out: list[Finding] = []
    for ep in ext.get("endpoints", []):
        rows = ep.get("hr_rows", [])
        for i, r in enumerate(rows):
            r.setdefault("label", f"{ep['name']} / {r.get('subgroup') or r.get('partition') or i + 1}")
            out += hr_checks.check_row(r)
            out += cox_gap.findings(r, ep, _rng(seed, ep["name"], i, r), mc)
        out += forest_local.findings(ep)
        for arm in ep.get("arms", []):
            out += km_checks.check_arm(arm, ep["name"])
        out += censor_grid.findings(ep, bootstrap, seed + 43711)
    out += km_checks.nested_endpoints(ext.get("endpoints", []))
    for co in ext.get("count_outcomes", []):
        out += count_outcome_check.run(co)
    if ext.get("consistency"):
        out += consistency_check.run(ext["consistency"])
    if ext.get("baseline"):
        out += baseline_table_check.run(ext["baseline"])
    for b in ext.get("baselines", []):      # several tables, e.g. by sex
        fs = baseline_table_check.run(b)
        for f in fs:
            f.item = f"[{b.get('label', '?')}] {f.item}"
        out += fs
    return out


def union_over_readings(base: list[Finding], variants: list[list[Finding]]) -> list[Finding]:
    """A finding stands only if it holds under every reading of an ambiguous
    extraction; a p value becomes its maximum over readings."""
    if not variants:
        return base
    keyed = []
    for fs in [base] + variants:
        groups = defaultdict(list)
        for a in fs:
            groups[(a.check, a.item)].append(a)
        keyed.append(groups)
    for f in base:
        groups = [k.get((f.check, f.item), []) for k in keyed]
        alts = [a for g in groups for a in g]
        matched = all(len(g) == 1 for g in groups)
        if f.p_value is not None:
            f.p_value = max(a.p_value for a in alts if a.p_value is not None) if matched else 1.0
        if f.hit and (not matched or not all(a.hit for a in alts)):
            f.status = "not_excluded"
            f.message += " [not excluded under an alternative reading of the paper]"
        elif f.hit:
            sev = [a.severity for a in alts]
            if f.severity and "weak" in sev:
                f.severity = "weak"
    return base


def review_required(data):
    if isinstance(data, list):
        return any(review_required(v) for v in data)
    if isinstance(data, dict):
        return bool(data.get("auto") or data.get("uncertain")
                    or data.get("extraction") == "auto_regex"
                    or any(review_required(v) for v in data.values()))
    return False


def evaluate(ext, variants=(), **kw):
    fs = union_over_readings(run_all(ext, **kw), [run_all(v, **kw) for v in variants])
    g = grade(fs)
    if not any(ext.get(k) for k in ("endpoints", "baseline", "baselines", "count_outcomes", "consistency")):
        g["level"] = None
        g["reasons"] = ["no checkable content in the extraction"]
    elif any(review_required(v) for v in [ext, *variants]) or (ext.get("ambiguous_readings") and not variants):
        g["level"] = None
        g["reasons"] = ["draft, uncertain transcription or unresolved readings"]
    return fs, g


LEVEL_TEXT = {None: "Unrated - empty, draft or ambiguous extraction",
              3: "Level 3 - strong constraint violation or very small test p value",
              2: "Level 2 - weak constraint violation or small test p value",
              1: "Level 1 - consistency items, or a test with p < 0.05",
              0: "Level 0 - nothing found by the checks that could run"}
SECTIONS = [("constraint", "Constraint violations"),
            ("test", "Tests (each p is evidence on its own; not corrected across tests)"),
            ("consistency", "Consistency items (typos, sums, cross-references; never above level 1)")]


def report_md(ext: dict, findings: list[Finding], g: dict) -> str:
    p = ext.get("paper", {})
    L = [f"# Sieve: {p.get('id', '?')}", "", f"{p.get('citation', '')}", "",
         f"**{LEVEL_TEXT[g['level']]}**. " + "; ".join(g["reasons"]) + ".", "",
         f"Tests run: {g['tests_run']}; smallest p "
         f"{'%.3g' % g['min_p'] if g['min_p'] is not None else 'none'}; "
         f"{g['tests_below_0.05']} with p < 0.05. "
         "Levels are provisional and are not probabilities of error or misconduct.", ""]
    for cat, title in SECTIONS:
        rows = [f for f in findings if f.category == cat and
                (f.status in ("infeasible", "flag", "implausible") or (cat == "test" and f.p_value is not None))]
        if cat == "test":
            rows = sorted(rows, key=lambda f: f.p_value)[:15]
        if not rows:
            continue
        L += [f"## {title}", "", "| Check | Item | Finding | Severity / p | Source |", "|---|---|---|---|---|"]
        for f in rows:
            mark = f.severity or (f"p={f.p_value:.3g}" if f.p_value is not None else "")
            L.append(f"| {f.check} | {f.item} | {f.message.replace('|', '/')} | {mark} | "
                     f"{str(f.source or '').replace('|', '/')} |")
        L.append("")
    if g["checks_skipped"]:
        L += ["## Checks that could not run", ""]
        L += [f"- {k}: {v}" for k, v in sorted(g["checks_skipped"].items())]
        L.append("")
    seen, assum = set(), []
    for f in findings:
        if f.status in ("infeasible", "flag", "implausible"):
            for a in f.assumptions:
                if a not in seen:
                    seen.add(a); assum.append(f"- {a}")
    if assum:
        L += ["## Assumptions behind the findings", ""] + assum + [""]
    return "\n".join(L) + "\n"


def _audit_file(path, variants, mc, bootstrap):
    ext = json.load(open(path, encoding="utf-8-sig"))
    fs, g = evaluate(ext, [json.load(open(v, encoding="utf-8-sig")) for v in variants],
                     mc=mc, bootstrap=bootstrap)
    res = {"paper": ext.get("paper"), "grade": g,
           "findings": [dict(f.to_dict(), category=f.category) for f in fs]}
    return ext, fs, g, json.dumps(res, indent=2, ensure_ascii=False, default=str)


def batch(folder, out_dir, mc, bootstrap):
    """Audit every *.json in folder; one findings file and report per paper, plus levels.csv."""
    import csv
    import glob
    import os
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for path in sorted(glob.glob(os.path.join(folder, "*.json"))):
        if path.endswith(".findings.json"):
            continue
        stem = os.path.splitext(os.path.basename(path))[0]
        try:
            ext, fs, g, txt = _audit_file(path, [], mc, bootstrap)
        except Exception as e:                      # one bad file must not stop the batch
            rows.append({"file": stem, "level": "error", "reasons": f"{type(e).__name__}: {e}"})
            continue
        open(os.path.join(out_dir, stem + ".findings.json"), "w", encoding="utf-8").write(txt)
        open(os.path.join(out_dir, stem + ".md"), "w", encoding="utf-8").write(report_md(ext, fs, g))
        rows.append({"file": stem, "level": "unrated" if g["level"] is None else g["level"],
                     "strong_constraints": g.get("strong_constraints"),
                     "weak_constraints": g.get("weak_constraints"),
                     "tests_run": g.get("tests_run"), "min_p": g.get("min_p"),
                     "consistency_items": g.get("consistency_items"),
                     "tests_below_0.05": g.get("tests_below_0.05"),
                     "reasons": "; ".join(g.get("reasons", []))})
    cols = ["file", "level", "strong_constraints", "weak_constraints", "tests_run",
            "min_p", "tests_below_0.05", "consistency_items", "reasons"]
    with open(os.path.join(out_dir, "levels.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} papers -> {out_dir}/levels.csv")
    for lv in (3, 2, 1, 0, "unrated", "error"):
        k = sum(r["level"] == lv for r in rows)
        if k:
            print(f"  level {lv}: {k}")


def main(argv=None):
    import os
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json", help="one extraction JSON, or a folder of them (batch mode)")
    ap.add_argument("--out", help="findings JSON (single file) or output folder (batch mode)")
    ap.add_argument("--report")
    ap.add_argument("--variants", nargs="*", default=[],
                    help="alternative extractions (ambiguous readings); findings must hold under all")
    ap.add_argument("--mc", type=int, default=3999, help="Cox simulations per scenario (0 skips)")
    ap.add_argument("--bootstrap", type=int, default=3999, help="Q_C bootstrap replicates")
    a = ap.parse_args(argv)
    if os.path.isdir(a.json):
        if not a.out:
            ap.error("batch mode needs --out OUTPUT_FOLDER")
        batch(a.json, a.out, a.mc, a.bootstrap)
        return 0
    ext, fs, g, txt = _audit_file(a.json, a.variants, a.mc, a.bootstrap)
    if a.out:
        open(a.out, "w", encoding="utf-8").write(txt)
    if a.report:
        open(a.report, "w", encoding="utf-8").write(report_md(ext, fs, g))
    print(json.dumps({"level": g["level"], "reasons": g["reasons"]}, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
