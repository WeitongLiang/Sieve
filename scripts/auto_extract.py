"""Conservative regex pre-extraction from full text (JATS XML or plain text).

Purpose: large-scale calibration (base rates of each check on many papers)
and a first draft for the AI's careful extraction. It NEVER replaces the
AI/human extraction for a paper that will be graded: regexes mis-pair
numbers, and every auto row is marked "auto": true, "uncertain": true.

Extracts
  * HR / CI triples:  "hazard ratio 0.68; 95% CI, 0.56 to 0.82",
                      "HR 0.43 (95% CI 0.21-0.89)", "HR 0·75 [0·59–0·93]"
    -> endpoints[0].hr_rows (ci_method unknown, no event counts, so only the
       Wald-symmetry check runs and its failures are Tier C)
  * count / denominator / percentage: "136/533 (25.5%)", "187 of 533 (35.1%)"
    -> consistency.counts (Tier-A arithmetic check)

    python auto_extract.py PMC123.xml --id PMC123 > extraction.json
"""
from __future__ import annotations

import argparse
import html
import json
import re
import sys

NUM = r"(\d{1,3}(?:\.\d{1,4})?)"
DASH = r"\s*(?:to|-|,)\s*"
HR_RE = re.compile(
    r"(?:hazard ratio|\bHR\b|\baHR\b)(?:\s*\[HR\])?"
    r"(?:[^0-9;()\[\]]{0,60}?)"           # e.g. "for death", ", adjusted"
    r"[,:=]?\s*(?:was\s*|of\s*)?" + r"(\d{1,2}\.\d{1,4})" +
    r"\s*[;,(\[]?\s*"
    r"(?:(\d{2}(?:\.\d{1,2})?)\s*%\s*(?:CI|confidence interval|CrI)\s*[,:]?\s*)?"
    r"[(\[]?\s*" + r"(\d{1,2}\.\d{1,4})" + DASH + r"(\d{1,3}\.\d{1,4})",
    re.I)
COUNT_RE = re.compile(
    r"(?<![\d.])(\d{1,5})\s*(?:/|of)\s*(\d{1,5})(?:\s+(?:patients|participants|subjects|women|men))?"
    r"\s*[(\[]\s*(\d{1,3}(?:\.\d{1,2})?)\s*%\s*[)\]]")


def normalise(text: str) -> str:
    text = html.unescape(text)
    text = re.sub(r"<[^>]+>", " ", text)                     # strip XML tags
    text = text.replace("·", ".").replace("‧", ".")  # Lancet decimal point
    text = re.sub(r"[‐-―−]", "-", text)          # dashes / minus
    text = re.sub(r"[   ]", " ", text)           # thin spaces
    return re.sub(r"\s+", " ", text)


def extract(text: str, paper_id: str = "?") -> dict:
    t = normalise(text)
    rows, seen = [], set()
    for m in HR_RE.finditer(t):
        hr, lvl, lo, hi = m.group(1), m.group(2), m.group(3), m.group(4)
        try:
            h, l, u = float(hr), float(lo), float(hi)
        except ValueError:
            continue
        if not (0 < l <= h <= u) or u > 100:
            continue                      # mis-parse or not a CI
        key = (hr, lo, hi, lvl)
        if key in seen:
            continue
        seen.add(key)
        ctx = t[max(0, m.start() - 80): m.end() + 20]
        rows.append({"label": f"auto#{len(rows)+1}", "hr": hr, "lo": lo, "hi": hi,
                     "level": float(lvl) if lvl else 95, "level_stated": bool(lvl),
                     "ci_method": "unknown", "auto": True, "uncertain": True,
                     "context": ctx})
    counts, seenc = [], set()
    for m in COUNT_RE.finditer(t):
        num, den, pct = int(m.group(1)), int(m.group(2)), m.group(3)
        if den == 0 or num > den or (num, den, pct) in seenc:
            continue
        if float(pct) > 100:
            continue
        seenc.add((num, den, pct))
        counts.append({"label": f"auto count {num}/{den}", "num": num, "den": den,
                       "pct": pct, "auto": True, "uncertain": True,
                       "context": t[max(0, m.start() - 60): m.end() + 10]})
    return {"paper": {"id": paper_id, "extraction": "auto_regex"},
            "endpoints": [{"name": "auto", "hr_rows": rows}],
            "consistency": {"counts": counts}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help="JATS XML or plain-text file")
    ap.add_argument("--id", default=None)
    a = ap.parse_args(argv)
    text = open(a.file, encoding="utf-8", errors="replace").read()
    print(json.dumps(extract(text, a.id or a.file), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    sys.exit(main())
