"""Check extraction JSON files before they are audited: format, and which checks can run.

    python validate_input.py paper.json [more.json ...] [--quiet]
    python validate_input.py folder/            (every *.json in it)

For each file it reports
  errors    the file cannot be audited as written (bad JSON, missing names,
            a count that is not an integer, a printed number stored as a
            float, an interval with lo > hi)
  warnings  it can be audited, but some numbers lose information (numbers
            stored as floats lose their printed precision: 0.6 and 0.60 are
            different rounding cells), or a check is weaker than it could be
            (e.g. Cox bound without `hr_model`, so D/4 is used, not D1*D0/D)
  coverage  which checks ran on the file and which were skipped, with the
            reason the script gave (the audit runs with few simulations here)

Exit status 1 if any file has errors. See INPUT.md for the format.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# Printed decimals: keep as strings, exactly as printed.
PRINTED = {"hr", "lo", "hi", "S", "mean", "sd", "pct", "est", "estimate", "p", "p_value",
           "rate", "person_time", "pct_zero", "pct_any", "stat", "printed_p"}
# Counts: integers.
COUNTS = {"events", "events_arm1", "events_arm0", "events_total", "n", "n1", "n0",
          "n_randomized", "n_total", "n_arm1", "n_arm0", "a", "b", "num", "den",
          "total_events", "n_any", "n_zero"}
LIST_COUNTS = {"at_risk", "censored"}
NUMERIC_OK_AS_NUMBER = {"level", "t", "time", "times", "by", "per", "rate_per", "bounds", "max"}


IGNORED = {"design", "manual_review", "rarity", "expected", "supplement"}


def _walk(obj, path=""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield path + "." + k if path else k, k, v
            yield from _walk(v, path + "." + k if path else k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def format_problems(ext: dict) -> tuple[list[str], list[str]]:
    err, warn = [], []
    ignored = [k for k in ext if k in IGNORED]
    if ignored:
        warn.append(f"sections {ignored} are not used by any check (kept for the record)")
    if not any(k in ext for k in ("endpoints", "baseline", "baselines", "consistency", "count_outcomes")):
        err.append("no checkable section (endpoints, baseline, consistency, count_outcomes)")
    for p, k, v in _walk({k: v for k, v in ext.items() if k not in IGNORED}):
        if k in ("verified","primary","disjoint","exhaustive","binary_predictor") and type(v) is not bool:
            err.append(f"{p} must be a boolean")
        if k in ("table_id","ci_group","issue_id","independent_group","justification") and not (isinstance(v,str) and v.strip()):
            err.append(f"{p} must be nonempty text")
        if k == "sd_divisor" and v not in ("n","n-1"):
            err.append(f"{p} must be n or n-1")
        if k == "impact" and v not in ("material","severe"):
            err.append(f"{p} must be material or severe")
        if k in PRINTED and v is not None:
            if isinstance(v, float):
                warn.append(f"{p} = {v!r} is a float: give it as the printed string "
                            f"(e.g. \"{v}\" or \"{v}0\"), or its rounding precision is guessed")
            elif isinstance(v, int) and not isinstance(v, bool) and k not in ("p", "p_value"):
                warn.append(f"{p} = {v} is an integer: give it as the printed string")
            elif isinstance(v, str):
                t = v.strip().replace("·", ".").lstrip("<>=≤≥ ").replace("−", "-")
                if t and t.upper() not in ("NR", "NE", "NA", "NC", "REACHED", "NOT REACHED") and not t.endswith("%"):
                    try:
                        float(t)
                    except ValueError:
                        warn.append(f"{p} = {v!r} is not a number as written")
        if k in COUNTS and v is not None and not _is_int(v) and not (
                isinstance(v, list) and all(x is None or _is_int(x) for x in v)):
            err.append(f"{p} = {v!r} must be an integer count (or a list of them, one per arm)")
        if k in LIST_COUNTS and isinstance(v, list) and not all(x is None or _is_int(x) for x in v):
            err.append(f"{p} must be a list of integer counts")
    for p, k, v in _walk(ext):
        if isinstance(v, dict) and {"lo", "hi"} <= set(v):
            try:
                if float(str(v["lo"]).lstrip("<>")) > float(str(v["hi"]).lstrip("<>")):
                    err.append(f"{p}: lo {v['lo']} > hi {v['hi']}")
            except (TypeError, ValueError):
                pass
    no_model = []
    for i, ep in enumerate(ext.get("endpoints", [])):
        if "name" not in ep:
            err.append(f"endpoints[{i}] has no name")
        for j, r in enumerate(ep.get("hr_rows", [])):
            w = f"endpoints[{i}].hr_rows[{j}]"
            if not {"hr", "lo", "hi"} <= set(r):
                warn.append(f"{w}: needs hr, lo and hi")
                continue
            has_d = r.get("events_total") is not None or (
                r.get("events_arm1") is not None and r.get("events_arm0") is not None)
            if not has_d:
                warn.append(f"{w}: no event counts, so the Cox information bound (2.5) cannot run")
            elif r.get("events_arm1") is not None and not r.get("hr_model") and not r.get("model"):
                no_model.append(w)
    if no_model:
        warn.append(f"{len(no_model)} HR row(s) with arm event counts but no hr_model "
                    f"(first: {no_model[0]}): set hr_model \"cox\" where the paper says Cox, "
                    "otherwise the weaker D/4 bound is used")
    return err, warn


def coverage(ext: dict) -> tuple[Counter, dict]:
    import run_audit
    fs = run_audit.run_all(json.loads(json.dumps(ext)), mc=19, bootstrap=19)
    ran, skipped = Counter(), defaultdict(list)
    for f in fs:
        if f.status in ("not_applicable","cannot_determine"):
            skipped[f.check].append(f"{f.item}: {f.message}")
        elif f.tier != "info" and f.status != "info":
            ran[f.check] += 1
    return ran, skipped


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--quiet", action="store_true", help="only errors and the coverage line")
    a = ap.parse_args()
    files = []
    for p in a.paths:
        files += sorted(glob.glob(os.path.join(p, "*.json"))) if os.path.isdir(p) else [p]
    bad = 0
    for path in files:
        if path.endswith(".findings.json"):
            continue
        print(f"== {path}")
        try:
            ext = json.load(open(path, encoding="utf-8-sig"))
        except (OSError, json.JSONDecodeError) as e:
            print(f"  ERROR cannot read JSON: {e}")
            bad += 1
            continue
        err, warn = format_problems(ext)
        for e in err:
            print(f"  ERROR {e}")
        if not a.quiet:
            for w in warn:
                print(f"  warn  {w}")
        if err:
            bad += 1
            continue
        try:
            ran, skipped = coverage(ext)
        except Exception as e:  # report, keep going with the next file
            print(f"  ERROR the audit crashed on this file: {type(e).__name__}: {e}")
            bad += 1
            continue
        print(f"  ran   {sum(ran.values())} checks: " +
              ", ".join(f"{k} x{v}" for k, v in sorted(ran.items())) if ran else "  ran   nothing")
        if not a.quiet:
            for k, why in sorted(skipped.items()):
                print(f"  skip  {k} x{len(why)}: {why[0]}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
