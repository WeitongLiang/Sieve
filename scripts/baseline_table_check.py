"""Table 1 (baseline characteristics) checks.

Tier A (arithmetic):
  A.t1.pct          printed % consistent with count / arm n (rounding-aware)
  A.t1.level_sum    category counts sum to <= arm n (== n when complete)
  A.t1.median_range median inside printed range / IQR ordered (if given)
  A.t1.bounded_sd   Bhatia-Davis: data confined to [a, b] (e.g. eligibility
                    age 18-65, a 0-10 scale) with mean m have SD <= sqrt((m-a)(b-m));
                    rounding-aware. Give "bounds": [a, b] on the variable.
Tier B (Carlisle-type rarity; null = simple randomisation, independent variables):
  B.t1.carlisle     continuous variables: Stouffer combination of per-variable
                    one-way ANOVA F p values (exact F; two arms = pooled t),
                    both tails (too similar / too different). Rounding-aware:
                    max-p over the rounding cells: the similarity tail uses
                    each variable's smallest p over its cell, the difference
                    tail its largest (valid for any unrounded truth).
  B.t1.categorical_different  categorical variables: Pearson chi-square,
                    Bonferroni 'too different' tail only (the similarity tail
                    is invalid under discreteness; see the simulation test).
  B.t1.variable     any single variable with p < 1e-6 or p > 1 - 1e-6
Stratification variables must be marked "stratified": true and are excluded
(their balance is forced by design). Minimisation / small blocks shrink
differences of correlated variables too: say so when interpreting.

Input ("baseline" section of the extraction):
  {"arms": ["Durvalumab", "Comparison"], "n": [533, 530],
   "variables": [
     {"name": "Age", "type": "continuous", "summary": "sd",
      "values": [{"mean": "64.8", "sd": "9.0"}, {"mean": "65.1", "sd": "8.7"}]},
     {"name": "Sex", "type": "categorical", "stratified": false, "complete": true,
      "levels": [{"level": "Male", "counts": [437, 433], "pcts": ["82.0", "81.7"]},
                 {"level": "Female", "counts": [96, 97], "pcts": ["18.0", "18.3"]}]},
     {"name": "Age", "type": "median", "values": [{"median": "65", "lo": "34", "hi": "84"}, ...]}]}
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from common import (Finding, chi2_cdf, dump, f_sf, infer_decimals, norm_cdf,
                    norm_ppf, rounding_cell)
from consistency_check import pct_consistent


def anova_p(means, sds, ns):
    N, k = sum(ns), len(ns)
    gm = sum(m * n for m, n in zip(means, ns)) / N
    ssb = sum(n * (m - gm) ** 2 for m, n in zip(means, ns))
    ssw = sum((n - 1) * s * s for s, n in zip(sds, ns))
    if ssw <= 0:
        return 0.0 if ssb > 0 else 1.0
    F = (ssb / (k - 1)) / (ssw / (N - k))
    return f_sf(F, k - 1, N - k)


def _ssb(means, ns):
    gm = sum(m * n for m, n in zip(means, ns)) / sum(ns)
    return sum(n * (m - gm) ** 2 for m, n in zip(means, ns))


def _ssb_min_over_box(boxes, ns):
    """min over the means' rounding box of the between-group SS:
    min_c sum n_i (clip(c, box_i) - c)^2 is convex in c (golden section)."""
    lo = min(b[0] for b in boxes); hi = max(b[1] for b in boxes)
    f = lambda c: sum(n * (min(max(c, b[0]), b[1]) - c) ** 2 for b, n in zip(boxes, ns))
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    for _ in range(200):
        c1, c2 = b - g * (b - a), a + g * (b - a)
        if f(c1) <= f(c2):
            b = c2
        else:
            a = c1
    c = (a + b) / 2
    return [min(max(c, bx[0]), bx[1]) for bx in boxes]


def _ssb_max_over_box(boxes, ns):
    """max of a convex function over a box is at a vertex: enumerate for k <= 10."""
    k = len(boxes)
    if k > 10:          # fallback: push away from the grand mean (exact for k = 2)
        mid = [(b[0] + b[1]) / 2 for b in boxes]
        gm = sum(m * n for m, n in zip(mid, ns)) / sum(ns)
        return [b[1] if m >= gm else b[0] for b, m in zip(boxes, mid)]
    best, arg = -1.0, None
    for mask in range(2 ** k):
        ms = [boxes[i][(mask >> i) & 1] for i in range(k)]
        v = _ssb(ms, ns)
        if v > best:
            best, arg = v, ms
    return arg


def anova_p_cell(vals, ns):
    """Range of the exact-F p value over the rounding cells of the printed
    means and SDs (closed cells). Returns (p_for_reference, (p_min, p_max), p_printed).
    Max-p proposition: a Tier-3 test on rounded summaries is valid if every
    per-variable p is replaced by its least favourable value over the cell,
    i.e. p_min for the 'too similar' tail and p_max for the 'too different'
    tail (the Stouffer statistic is monotone in each p)."""
    means = [float(v["mean"]) for v in vals]
    sds = [float(v["sd"]) for v in vals]
    hm = [0.5 * 10 ** -infer_decimals(str(v["mean"])) for v in vals]
    hs = [0.5 * 10 ** -infer_decimals(str(v["sd"])) for v in vals]
    boxes = [(m - h, m + h) for m, h in zip(means, hm)]
    p_lo = anova_p(_ssb_max_over_box(boxes, ns), [max(s - h, 1e-12) for s, h in zip(sds, hs)], ns)
    p_hi = anova_p(_ssb_min_over_box(boxes, ns), [s + h for s, h in zip(sds, hs)], ns)
    p_mid = anova_p(means, sds, ns)
    ref = 0.5 if p_lo <= 0.5 <= p_hi else (p_hi if p_hi < 0.5 else p_lo)
    return ref, (p_lo, p_hi), p_mid


def chisq_p(table):
    """Pearson chi-square p for an r x c table of counts (rows = levels)."""
    rows = [r for r in table if sum(r) > 0]
    if len(rows) < 2:
        return None
    col = [sum(r[j] for r in rows) for j in range(len(rows[0]))]
    N = sum(col)
    X2 = 0.0
    for r in rows:
        rs = sum(r)
        for j, o in enumerate(r):
            e = rs * col[j] / N
            if e > 0:
                X2 += (o - e) ** 2 / e
    df = (len(rows) - 1) * (len(col) - 1)
    return 1 - chi2_cdf(X2, df)


def _hyper_logpmf(k, N, K, n):
    lc = lambda a, b: math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)
    return lc(K, k) + lc(N - K, n - k) - lc(N, n)


def similarity_p_exact(x1: int, n1: int, x2: int, n2: int) -> float:
    """Exact conditional (hypergeometric, margins fixed) probability that the
    two arms' proportions are at least as close as observed:
    P(|X1/n1 - X2/n2| <= observed). Includes the observed table, so the p
    value is super-uniform under H0 (valid, conservative)."""
    N, K = n1 + n2, x1 + x2
    obs = abs(x1 / n1 - x2 / n2)
    tot = 0.0
    for k in range(max(0, K - n2), min(K, n1) + 1):
        if abs(k / n1 - (K - k) / n2) <= obs + 1e-12:
            tot += math.exp(_hyper_logpmf(k, N, K, n1))
    return min(1.0, tot)


def run(spec: dict) -> list[Finding]:
    out: list[Finding] = []
    ns = spec.get("n")
    arms = spec.get("arms") or [f"arm{i}" for i in range(len(ns or []))]
    ps, used, cat_ps, sim_ps = [], [], [], []
    for v in spec.get("variables", []):
        name = v.get("name", "?")
        typ = v.get("type", "continuous")
        src = v.get("source", spec.get("source"))
        if typ == "categorical":
            levels = v.get("levels", [])
            vn = v.get("n", ns)          # per-variable denominators (e.g. 73/124)
            for j in range(len(vn)):
                tot = sum(l["counts"][j] for l in levels if l.get("counts"))
                if tot > vn[j] or (v.get("complete") and tot != vn[j]):
                    out.append(Finding("A.t1.level_sum", "A", "fail", f"Table 1 / {name}",
                                       f"{arms[j]}: category counts sum to {tot}, n = {vn[j]}.",
                                       source=src))
                for l in levels:
                    if l.get("pcts") and l.get("counts") is not None:
                        if not pct_consistent(l["counts"][j], vn[j], l["pcts"][j]):
                            out.append(Finding("A.t1.pct", "A", "fail",
                                               f"Table 1 / {name} / {l['level']} / {arms[j]}",
                                               f"{l['counts'][j]}/{vn[j]} = "
                                               f"{100*l['counts'][j]/vn[j]:.2f}% but printed {l['pcts'][j]}%.",
                                               alternative_explanations=["% of non-missing", "typo"],
                                               source=src))
            if not v.get("stratified"):
                p = chisq_p([l["counts"] for l in levels if l.get("counts")])
                if p is not None:
                    cat_ps.append((name, p))
                # exact similarity tail for binary variables of a 2-arm table
                if len(vn) == 2 and levels and levels[0].get("counts") and \
                        (len(levels) == 1 or (len(levels) == 2 and v.get("complete"))):
                    c = levels[0]["counts"]
                    sim_ps.append((name, similarity_p_exact(c[0], vn[0], c[1], vn[1])))
        elif typ == "continuous":
            vals = v["values"]
            vns = [x.get("n", ns[j]) for j, x in enumerate(vals)]
            if v.get("summary") == "sem":
                vals = [dict(x, sd=str(float(x["sd"]) * math.sqrt(n))) for x, n in zip(vals, vns)]
            if v.get("bounds"):
                a_, b_ = map(float, v["bounds"])
                for j, x in enumerate(vals):
                    mlo, mhi = rounding_cell(float(x["mean"]), infer_decimals(str(x["mean"])))
                    slo, _ = rounding_cell(float(x["sd"]), infer_decimals(str(x["sd"])))
                    # max over the mean cell of sqrt((m-a)(b-m)); n/(n-1) for sample SD
                    mm = min(max((a_ + b_) / 2, mlo), mhi)
                    nn = vns[j]
                    sd_max = math.sqrt(max((mm - a_) * (b_ - mm), 0) * nn / max(nn - 1, 1))
                    if slo > sd_max + 1e-12:
                        out.append(Finding("A.t1.bounded_sd", "A", "fail", f"Table 1 / {name} / {arms[j]}",
                                           f"SD {x['sd']} exceeds the maximum {sd_max:.3f} possible for "
                                           f"values in [{a_:g}, {b_:g}] with mean {x['mean']}.",
                                           alternative_explanations=["eligibility not enforced", "SEM/SD mix-up"],
                                           source=src))
                    else:
                        lc_max = min(mhi - a_, b_ - mlo) * math.sqrt(nn / max(nn - 1, 1))
                        if slo > lc_max + 1e-12:
                            out.append(Finding("C.t1.bounded_sd_logconcave", "C", "flag",
                                               f"Table 1 / {name} / {arms[j]}",
                                               f"SD {x['sd']} > {lc_max:.2f} = distance from mean {x['mean']} to "
                                               f"the nearer bound of [{a_:g}, {b_:g}]: impossible for a "
                                               "log-concave (unimodal) distribution inside the bounds.",
                                               alternative_explanations=["values outside the stated range",
                                                                         "bimodal or heavily skewed sample"],
                                               source=src))
                        out.append(Finding("A.t1.bounded_sd", "A", "pass", f"Table 1 / {name} / {arms[j]}",
                                           f"SD {x['sd']} <= max {sd_max:.2f} for range [{a_:g}, {b_:g}] "
                                           f"(ratio {float(x['sd'])/sd_max:.2f}).",
                                           details={"sd_ratio_to_max": float(x['sd']) / sd_max}))
            p, rng, pmid = anova_p_cell(vals, vns)
            if not v.get("stratified"):
                ps.append(rng); used.append((name, "anova", [round(rng[0], 5), round(rng[1], 5)]))
            if rng[1] < 1e-6 or rng[0] > 1 - 1e-6:
                out.append(Finding("B.t1.variable", "B", "flag", f"Table 1 / {name}",
                                   f"Single variable p in [{rng[0]:.3g}, {rng[1]:.3g}] "
                                   "over rounding cells.", p_value=min(rng[1], 1 - rng[0]),
                                   alternative_explanations=["SD/SEM mislabelled", "typo in a mean",
                                                             "different n for this variable"],
                                   source=src))
        elif typ == "median":
            for j, x in enumerate(v["values"]):
                m, lo, hi = (float(x[k]) for k in ("median", "lo", "hi"))
                if not lo <= m <= hi:
                    out.append(Finding("A.t1.median_range", "A", "fail",
                                       f"Table 1 / {name} / {arms[j]}",
                                       f"Median {m} outside ({lo}, {hi}).", source=src))
    if ps:
        zq = lambda p: norm_ppf(1 - min(max(p, 1e-15), 1 - 1e-15))
        # z_i large = variable differs more than chance; Z small = too similar.
        # Max-p over rounding: the similarity tail uses each variable's smallest
        # p over its cell, the difference tail each variable's largest p.
        Z_sim = sum(zq(r[0]) for r in ps) / math.sqrt(len(ps))
        Z_dif = sum(zq(r[1]) for r in ps) / math.sqrt(len(ps))
        p_similar = norm_cdf(Z_sim)
        p_different = 1 - norm_cdf(Z_dif)
        p2 = min(1.0, 2 * min(p_similar, p_different))
        out.append(Finding("B.t1.carlisle", "B", "pass" if p2 >= 1e-3 else "flag", "Table 1",
                           f"Stouffer over {len(ps)} variables: p(too similar)={p_similar:.3g}, "
                           f"p(too different)={p_different:.3g}", p_value=p2,
                           details={"per_variable": used},
                           assumptions=["simple randomisation; stratification variables excluded",
                                        "independent variables (correlation inflates both tails)",
                                        "max-p over rounding cells (each tail uses its least "
                                        "favourable per-variable p)"],
                           alternative_explanations=["correlated variables", "minimisation/stratified blocks",
                                                     "SD/SEM mislabelled", "subset denominators"]))
    if len(sim_ps) >= 3:
        # Fisher combination of exact, super-uniform p values (independent
        # variables): valid and conservative under H0.
        X = -2 * sum(math.log(max(p, 1e-300)) for _, p in sim_ps)
        from common import chi2_cdf
        pf = 1 - chi2_cdf(X, 2 * len(sim_ps))
        out.append(Finding("B.t1.categorical_similar", "B", "pass" if pf >= 1e-3 else "flag",
                           "Table 1 (categorical)",
                           f"Exact conditional similarity over {len(sim_ps)} binary variables: "
                           f"Fisher p(too similar) = {pf:.3g}; "
                           f"{sum(1 for _, p in sim_ps if p < 0.1)} variable(s) with p < 0.1",
                           p_value=pf, details={"per_variable": [(n, round(p, 4)) for n, p in sim_ps]},
                           assumptions=["simple randomisation (not stratified on these variables)",
                                        "independent variables",
                                        "exact hypergeometric p, conditional on margins (super-uniform)"],
                           alternative_explanations=["stratified / minimised allocation on these variables",
                                                     "correlated variables"]))
    if cat_ps:
        # Discreteness: identical category counts give p = 1 with non-negligible
        # probability, which wrecks a 'too similar' Stouffer tail (validated by
        # tests/sim_validate_baseline.py). Use only the 'too different' tail.
        pmin = min(p for _, p in cat_ps)
        pb = min(1.0, len(cat_ps) * pmin)
        out.append(Finding("B.t1.categorical_different", "B", "pass" if pb >= 1e-3 else "flag",
                           "Table 1 (categorical)",
                           f"Bonferroni over {len(cat_ps)} categorical variables: "
                           f"p(any too different) = {pb:.3g}", p_value=pb,
                           details={"per_variable": [(n, round(p, 5)) for n, p in cat_ps]},
                           assumptions=["Pearson chi-square approximation",
                                        "similarity tail not tested for categorical (TODO: exact/mid-p)"]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    a = ap.parse_args(argv)
    print(dump(run(json.load(open(a.json, encoding="utf-8")))))


if __name__ == "__main__":
    sys.exit(main())
