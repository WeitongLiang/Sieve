"""Run the audit over a downloaded sample corpus and tabulate base rates.

For each article folder under <samples>/<set>/<id>/ it uses, in order:
  extraction.json   careful AI/human extraction (preferred)
  fulltext.xml      auto_extract.py regex pre-extraction (calibration only)
and writes
  <out>/per_paper.csv      one row per article: counts per check and status,
                           the provisional level and the grading counts
  <out>/per_check.csv      per set: share of articles with >=1 fail / flag for
                           each check, and mean count per article
  <out>/findings.jsonl     every fail/flag finding with its context

Use these tables to set thresholds: e.g. if 5% of control papers have an
arithmetic failure, an arithmetic failure alone says almost nothing about
integrity; a check that fails in 0/300 controls and in 10/80 retracted
papers is informative. Auto-extracted rows have regex error: inspect
findings.jsonl contexts before trusting a rate.

    python scripts/calibrate.py --samples ../samples --out ../calibration
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import auto_extract  # noqa: E402
import run_audit  # noqa: E402


def iter_articles(root):
    for s in sorted(os.listdir(root)):
        sd = os.path.join(root, s)
        if not os.path.isdir(sd):
            continue
        for a in sorted(os.listdir(sd)):
            d = os.path.join(sd, a)
            if os.path.isdir(d) and not a.startswith("_"):
                yield s, a, d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", default=os.path.join(HERE, "..", "..", "..", "samples"))
    ap.add_argument("--out", default=os.path.join(HERE, "..", "..", "..", "calibration"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    per_paper, per_set = [], defaultdict(list)
    fj = open(os.path.join(a.out, "findings.jsonl"), "w", encoding="utf-8")
    for s, aid, d in iter_articles(a.samples):
        meta = {}
        if os.path.exists(os.path.join(d, "meta.json")):
            meta = json.load(open(os.path.join(d, "meta.json"), encoding="utf-8"))
        if os.path.exists(os.path.join(d, "extraction.json")):
            ext = json.load(open(os.path.join(d, "extraction.json"), encoding="utf-8"))
            src = "manual"
        elif os.path.exists(os.path.join(d, "fulltext.xml")):
            txt = open(os.path.join(d, "fulltext.xml"), encoding="utf-8", errors="replace").read()
            ext = auto_extract.extract(txt, aid)
            src = "auto"
        else:
            continue
        try:
            fs, g = run_audit.evaluate(ext)
        except Exception as e:  # keep going on malformed extractions
            print(f"{s}/{aid}: error {e!r}", file=sys.stderr)
            continue
        cnt = Counter(f"{f.check}:{f.status}" for f in fs)
        row = {"set": s, "id": aid, "extraction": src, "journal": meta.get("journal"),
               "year": meta.get("year"), "retracted": meta.get("retracted"),
               "level": g["level"], "strong_constraints": g["strong_constraints"],
               "weak_constraints": g["weak_constraints"], "tests_run": g["tests_run"],
               "min_p": g["min_p"], "consistency_items": g["consistency_items"],
               "tests_below_0.05": g["tests_below_0.05"],
               "n_hr_rows": sum(len(e.get("hr_rows", [])) for e in ext.get("endpoints", [])),
               "n_counts": len((ext.get("consistency") or {}).get("counts", []))}
        row.update(cnt)
        per_paper.append(row)
        per_set[(s, src)].append(cnt)
        for f in fs:
            if f.hit:
                rec = dict(f.to_dict(), category=f.category)
                rec.update(set=s, id=aid, extraction=src)
                # attach regex context for auto rows
                for e in ext.get("endpoints", []):
                    for r in e.get("hr_rows", []):
                        if r.get("label") == f.item and r.get("context"):
                            rec["context"] = r["context"]
                for c in (ext.get("consistency") or {}).get("counts", []):
                    if c.get("label") == f.item and c.get("context"):
                        rec["context"] = c["context"]
                fj.write(json.dumps(rec, ensure_ascii=False) + "\n")
    fj.close()
    keys = sorted({k for r in per_paper for k in r})
    base = ["set", "id", "extraction", "journal", "year", "retracted", "level",
            "strong_constraints", "weak_constraints", "tests_run", "min_p",
            "consistency_items", "tests_below_0.05", "n_hr_rows", "n_counts"]
    keys = base + [k for k in keys if k not in base]
    with open(os.path.join(a.out, "per_paper.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in per_paper:
            w.writerow({k: r.get(k, 0 if ":" in k else "") for k in keys})
    with open(os.path.join(a.out, "per_check.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "extraction", "n_articles", "check:status", "articles_with_any", "share", "mean_per_article", "n_with_recorded_verdict_any_tier"])
        for (s, src), cnts in per_set.items():
            n = len(cnts)
            allk = sorted({k for c in cnts for k in c if k.endswith((":infeasible", ":implausible", ":flag"))})
            for k in allk:
                hit = sum(1 for c in cnts if c.get(k))
                # Some checks only emit on a hit. Recorded verdicts are not eligibility.
                suffix = k.split(".",1)[-1].rsplit(":",1)[0]
                eligible = sum(any(c.get(tier+"."+suffix+":"+status) for tier in "ABC"
                                   for status in ("infeasible", "implausible", "flag", "not_excluded")) for c in cnts)
                w.writerow([s, src, n, k, hit, f"{hit/n:.3f}", f"{sum(c.get(k,0) for c in cnts)/n:.3f}",
                            eligible])
    levels = Counter((r["set"], r["level"]) for r in per_paper)
    print(f"{len(per_paper)} articles audited -> {a.out}")
    for (s, L), c in sorted(levels.items(), key=lambda pair: str(pair[0])):
        print(f"  {s}: level {L} x {c}")


if __name__ == "__main__":
    sys.exit(main())
