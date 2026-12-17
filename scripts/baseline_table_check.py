"""Table 1 (baseline characteristics). Report section 1.

Tests (local p values, graded):
  B.t1.variable   one continuous variable: two-sided exact F (two arms = pooled t),
                  2 x smaller tail, max-p over the rounding cells of every printed
                  mean and SD (report 1.1).
  B.t1.balance    one categorical variable, two arms: exact fixed-margin p_close,
                  Pearson ordering over the full table (report 1.3,
                  outcome_models.baseline_balance).
Constraint (graded by size):
  A.t1.bounded_sd Bhatia-Davis: values confined to the stated range [a, b] with
                  mean m have SD <= sqrt((m-a)(b-m) n/(n-1)); rounding-aware.
                  Strong when the smallest compatible SD exceeds the bound by > 10%.
Consistency (C1-C3, including A.cons.test_p):
  A.t1.pct, A.t1.level_sum, A.t1.median_range
Joint test:
  B.t1.similarity Proschan-Shaw L2 test that the continuous variables are jointly
                  too similar: lower tail of L2 = sum of per-variable chi-square
                  statistics, assuming every pair of variables correlated at
                  rho = 0.75 (Proschan & Shaw 2020, PLoS ONE 15:e0239121). Derived
                  or repeated variables ("derived": true, "duplicate_of": name, or
                  BMI beside weight, mean arterial pressure beside systolic and
                  diastolic) are dropped first.
Descriptive only (not graded):
  info.t1.similarity_independent  the same L2 under independence
  info.t1.stouffer  Stouffer sum of the per-variable p values, both tails.
Allocation factors ("stratified": true / "minimized": true) are omitted.

Input ("baseline" section of the extraction):
  {"arms": ["Durvalumab", "Comparison"], "n": [533, 530],
   "variables": [
     {"name": "Age", "type": "continuous", "summary": "sd", "bounds": [18, 80],
      "values": [{"mean": "64.8", "sd": "9.0"}, {"mean": "65.1", "sd": "8.7"}]},
     {"name": "Smoking", "type": "categorical", "complete": true,
      "levels": [{"level": "Current", "counts": [122, 130], "pcts": ["22.9", "24.5"]}, ...]},
     {"name": "Age", "type": "median", "values": [{"median": "65", "lo": "34", "hi": "84"}, ...]}]}
"""
from __future__ import annotations
from outcome_models import baseline_balance

import argparse
import json
import math
import sys

from common import (Finding, chi2_cdf, dump, f_sf, infer_decimals, norm_cdf,
                    norm_ppf, rounding_cell)
from consistency_grading import bind
from consistency_check import pct_consistent, _p_only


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


RHO_ASSUMED = 0.75     # Proschan & Shaw (2020): a bound that "almost surely overstates" the correlation


def chi2_ppf(q: float, df: int) -> float:
    """Inverse of chi2_cdf by bisection (stdlib only)."""
    if q <= 0:
        return 0.0
    lo, hi = 0.0, max(1.0, 2.0 * df)
    while chi2_cdf(hi, df) < q:
        hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if chi2_cdf(mid, df) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def l2_lower_tail(stat: float, k: int, d: int, rho: float, steps: int = 800) -> float:
    """P(L2 <= stat) for L2 = sum of k chi-square(d) statistics from variables with
    common pairwise correlation rho (Proschan & Shaw 2020, generalised to d = arms - 1
    orthogonal contrasts per variable). With an equicorrelation matrix,
    L2 = a*A + b*B, a = 1 + (k-1) rho, b = 1 - rho, A ~ chi2(d), B ~ chi2(d(k-1))
    independent; the tail is one integral over A (substitution x = (c/a) t^2)."""
    if stat <= 0:
        return 0.0
    if rho <= 0:
        return chi2_cdf(stat, d * k)
    a, b = 1 + (k - 1) * rho, 1 - rho
    if b <= 1e-12:
        return chi2_cdf(stat / a, d)
    xmax = stat / a
    norm = 2 ** (d / 2) * math.gamma(d / 2)

    def g(t):
        x = xmax * t * t
        # f_A(x) dx with dx = 2 xmax t dt; written to stay finite at t = 0 for d = 1
        dens = (xmax ** (d / 2)) * (t ** (d - 1)) * math.exp(-x / 2) * 2 / norm
        return dens * chi2_cdf((stat - a * x) / b, d * (k - 1))

    h = 1.0 / steps
    tot = g(0.0) + g(1.0)
    for i in range(1, steps):
        tot += (4 if i % 2 else 2) * g(i * h)
    return min(1.0, max(0.0, tot * h / 3))


_DERIVED = (("bmi", ("weight",)), ("body mass index", ("weight",)),
            ("mean arterial", ("systolic", "diastolic")), ("map", ("systolic", "diastolic")))


def _excluded_as_derived(name: str, names: list[str], v: dict) -> str | None:
    """Reason a continuous variable is left out of L2 as derived or repeated, or None."""
    if v.get("derived") or v.get("duplicate_of"):
        return f"declared {'duplicate of ' + v['duplicate_of'] if v.get('duplicate_of') else 'derived'}"
    low = name.lower()
    for key, needs in _DERIVED:
        hit = low == key or low.startswith(key + " ") or low.startswith(key + ",") or (len(key) > 3 and key in low)
        if hit and all(any(nd in o.lower() for o in names if o != name) for nd in needs):
            return f"derived from {' and '.join(needs)}"
    return None


def reported_p(spec, v):
    """Check a printed Table 1 p separately from randomization balance."""
    name = "Table 1 / " + v.get("name", "?")
    source = v.get("source", spec.get("source"))
    def skip(reason):
        return [Finding("A.cons.test_p", "info", "not_applicable", name, reason, source=source)]
    typ = v.get("type", "continuous")
    method = v.get("p_test", spec.get("p_tests", {}).get(typ))
    ns = v.get("n", spec.get("n"))
    if (not ns or len(ns)!=2 or v.get("p_sided",spec.get("p_sided",2))!=2 or
            any(v.get(k) or spec.get(k) for k in ("matched","paired","adjusted","weighted",
                "imputed","clustered","stratified","overlapping","multiplicity_adjusted"))):
        return skip("Requires a two-sided unadjusted comparison of two independent arms.")
    p = str(v.get("printed_p",v.get("p_value",v.get("p")))).strip().replace(" ","")
    try:
        if not 0<=float(p.removeprefix("<"))<=1 or any(c not in "0123456789.<" for c in p):
            raise ValueError
    except ValueError:
        return skip("Unsupported printed p format.")
    row = dict(type=method, p=p, source=source, label=name)
    if typ=="continuous" and method in ("t","pooled_t"):
        if v.get("summary","sd")!="sd":
            return skip("Requires mean and SD.")
        row["type"]="t"
        row["groups"]=[dict(x,n=x.get("n",ns[i])) for i,x in enumerate(v["values"])]
        if len(row["groups"])!=2 or any(x["n"]<2 or float(x["sd"])<=0 for x in row["groups"]):
            return skip("Need two valid samples with positive SD.")
    elif typ=="categorical" and method in ("chi2","fisher"):
        cells=[a.get("counts") for a in v.get("levels",[])]
        if not cells or any(not c or len(c)!=2 or min(c)<0 for c in cells):
            return skip("Incomplete categorical counts.")
        if len(cells)==1 and not v.get("complete"):
            cells.append([n-k for n,k in zip(ns,cells[0])])
        if (any(sum(c)<=0 or min(c)<0 for c in cells) or min(ns)<=0 or len(cells)<2
                or [sum(a) for a in zip(*cells)]!=list(ns)
                or (method=="fisher" and len(cells)!=2)):
            return skip("Incomplete or degenerate table, or unsupported Fisher dimensions.")
        row["table"]=[list(a) for a in zip(*cells)]
    else:
        return skip("Missing or unsupported p_test. Specify t, chi2 or fisher where stated.")
    return bind(_p_only(row), v, spec.get("table_id") or spec.get("source") or spec.get("label") or "Table 1")


def run(spec: dict, explicit_labels=()) -> list[Finding]:
    out: list[Finding] = []
    ns = spec.get("n")
    arms = spec.get("arms") or [f"arm{i}" for i in range(len(ns or []))]
    ps, used, sim = [], [], []
    for v in spec.get("variables", []):
        start = len(out)
        name = v.get("name", "?")
        typ = v.get("type", "continuous")
        if (name not in explicit_labels and "Table 1 / "+name not in explicit_labels
                and any(v.get(k) is not None for k in ("printed_p","p_value","p"))):
            out.extend(reported_p(spec,v))
        eligible = not (v.get("stratified") or v.get("minimized") or v.get("overlapping")
                        or spec.get("randomized") is False or spec.get("matched")
                        or spec.get("clustered") or spec.get("minimized"))
        src = v.get("source", spec.get("source"))
        if typ == "categorical":
            levels = v.get("levels", [])
            vn = v.get("n", ns)          # per-variable denominators (e.g. 73/124)
            for j in range(len(vn)):
                tot = sum(l["counts"][j] for l in levels if l.get("counts"))
                if not levels or any(not l.get("counts") for l in levels):
                    out.append(Finding("A.t1.level_sum","info","not_applicable",f"Table 1 / {name} / {arms[j]}",
                                       "Incomplete counts.",source=src))
                elif tot <= vn[j] and (not v.get("complete") or tot == vn[j]):
                    out.append(Finding("A.t1.level_sum","A","pass",f"Table 1 / {name} / {arms[j]}",
                                       f"Category counts compatible with n = {vn[j]}.",source=src))
                else:
                    out.append(Finding("A.t1.level_sum", "A", "fail", f"Table 1 / {name} / {arms[j]}",
                                       f"{arms[j]}: category counts sum to {tot}, n = {vn[j]}.",
                                       source=src))
                for l in levels:
                    if l.get("pcts") and l.get("counts") is not None:
                        if pct_consistent(l["counts"][j], vn[j], l["pcts"][j]):
                            out.append(Finding("A.t1.pct","A","pass",f"Table 1 / {name} / {l['level']} / {arms[j]}",
                                               "Percentage reproduced.",source=src))
                        else:
                            out.append(Finding("A.t1.pct", "A", "fail",
                                               f"Table 1 / {name} / {l['level']} / {arms[j]}",
                                               f"{l['counts'][j]}/{vn[j]} = "
                                               f"{100*l['counts'][j]/vn[j]:.2f}% but printed {l['pcts'][j]}%.",
                                               alternative_explanations=["% of non-missing", "typo"],
                                               source=src))
            if eligible:
                cells = [l["counts"] for l in levels if l.get("counts")]
                if len(vn) != 2:
                    cells = []
                if len(vn)==2 and cells and len(cells)==len(levels):
                    if len(cells)==1 and not v.get("complete"):
                        cells = cells+[[n-x for n,x in zip(vn,cells[0])]]
                    if len(cells)>1 and (v.get("complete") or len(levels)==1 or
                                        all(sum(c[j] for c in cells)==vn[j] for j in (0,1))):
                        out.append(baseline_balance(cells,vn,f"Table 1 / {name}"))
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
                        ratio = slo / sd_max if sd_max > 0 else float("inf")
                        out.append(Finding("A.t1.bounded_sd", "A", "fail", f"Table 1 / {name} / {arms[j]}",
                                           f"SD {x['sd']} exceeds the maximum {sd_max:.3f} possible for "
                                           f"values in [{a_:g}, {b_:g}] with mean {x['mean']} "
                                           f"(smallest compatible SD / bound = {ratio:.2f}).",
                                           severity="strong" if ratio > 1.10 else "weak",
                                           details={"sd_ratio_to_max": ratio},
                                           premise="stated",
                                           assumptions=[f"all values inside the stated range [{a_:g}, {b_:g}]"],
                                           alternative_explanations=["eligibility not enforced", "SEM/SD mix-up"],
                                           source=src))
                    else:
                        out.append(Finding("A.t1.bounded_sd", "A", "pass", f"Table 1 / {name} / {arms[j]}",
                                           f"SD {x['sd']} <= max {sd_max:.2f} for range [{a_:g}, {b_:g}].",
                                           details={"sd_ratio_to_max": float(x['sd']) / sd_max if sd_max else None}))
            p, rng, pmid = anova_p_cell(vals, vns)
            if eligible:
                ps.append(rng); used.append((name, "anova", [round(rng[0], 5), round(rng[1], 5)]))
                sim.append((name, len(vals) - 1, rng[0], v))
            # Emit the entire eligible family, including non-extreme rows.
            if eligible:
                p_var = min(1.0, 2 * min(rng[1], 1 - rng[0]))
                out.append(Finding("B.t1.variable", "B", "flag" if p_var < 1e-3 else "pass", f"Table 1 / {name}",
                                   f"Single variable p in [{rng[0]:.3g}, {rng[1]:.3g}] "
                                   "over rounding cells.", p_value=p_var,
                                   assumptions=["independent normal observations with common variance across arms",
                                                "allocation independent of this variable"],
                                   alternative_explanations=["SD/SEM mislabelled", "typo in a mean",
                                                             "different n for this variable"],
                                   source=src))
        elif typ == "median":
            for j, x in enumerate(v["values"]):
                m, lo, hi = (float(x[k]) for k in ("median", "lo", "hi"))
                if lo <= m <= hi:
                    out.append(Finding("A.t1.median_range","A","pass",f"Table 1 / {name} / {arms[j]}",
                                       "Median within limits.",source=src))
                else:
                    out.append(Finding("A.t1.median_range", "A", "fail",
                                       f"Table 1 / {name} / {arms[j]}",
                                       f"Median {m} outside ({lo}, {hi}).", source=src))
        bind(out[start:], v, spec.get("table_id") or spec.get("source") or spec.get("label") or "Table 1")
    if ps:
        # Descriptive only (report 1.1): variables in one table are correlated.
        zq = lambda p: norm_ppf(1 - min(max(p, 1e-15), 1 - 1e-15))
        Z_sim = sum(zq(r[0]) for r in ps) / math.sqrt(len(ps))
        Z_dif = sum(zq(r[1]) for r in ps) / math.sqrt(len(ps))
        out.append(Finding("info.t1.stouffer", "info", "info", "Table 1",
                           f"Stouffer over {len(ps)} variables (descriptive, not graded): "
                           f"p(too similar) <= {norm_cdf(Z_sim):.3g}, p(too different) <= {1 - norm_cdf(Z_dif):.3g}.",
                           details={"per_variable": used}))
    out += similarity_l2(sim, source=spec.get("source"))
    return out


def similarity_l2(sim, rho: float = RHO_ASSUMED, source=None) -> list[Finding]:
    """Proschan-Shaw L2 test of a table that is too similar (graded, report 1.1).

    Each eligible continuous variable contributes X_i = chi2_d quantile of (1 - p_i),
    p_i its ANOVA/t p value at the least favourable rounding for similarity (the
    smallest p over the cells), d = arms - 1. Small L2 = sum X_i means too similar.
    The p value assumes every pair of variables correlated at rho = 0.75, a bound
    that real Table 1 correlations rarely approach; the independence p is reported
    as description only. Derived or repeated variables are dropped first."""
    names = [x[0] for x in sim]
    keep, dropped = [], []
    for name, d, p, v in sim:
        why = _excluded_as_derived(name, names, v)
        (dropped.append((name, why)) if why else keep.append((name, d, p)))
    if len(keep) < 2 or len({d for _, d, _ in keep}) != 1:
        return []
    d, k = keep[0][1], len(keep)
    stat = sum(chi2_ppf(1 - min(max(p, 1e-300), 1.0), d) for _, _, p in keep)
    p_rho = l2_lower_tail(stat, k, d, rho)
    p_ind = l2_lower_tail(stat, k, d, 0.0)
    sens = {str(r): l2_lower_tail(stat, k, d, r) for r in (0.5, 0.9, 1.0)}
    det = {"L2": stat, "k": k, "df_per_variable": d, "rho_assumed": rho, "p_independent": p_ind,
           "p_by_rho": sens, "variables": [n for n, _, _ in keep],
           "excluded_derived": [f"{n}: {w}" for n, w in dropped]}
    fs = [Finding("B.t1.similarity", "B", "flag" if p_rho < 1e-3 else "pass", "Table 1",
                  f"Proschan-Shaw L2 = {stat:.4g} over {k} continuous variables (chi2 with {d} df each): "
                  f"lower tail {p_rho:.3g} assuming every pair of variables correlated at rho = {rho:g} "
                  f"(sensitivity: rho 0.5 -> {sens['0.5']:.2g}, 0.9 -> {sens['0.9']:.2g}, 1 -> {sens['1.0']:.2g}).",
                  p_value=p_rho, details=det,
                  assumptions=[f"common pairwise correlation rho = {rho:g} between baseline variables "
                               "(a deliberately high bound; Proschan & Shaw 2020)",
                               "each per-variable p at its least favourable rounding",
                               "simple randomization of these variables (allocation factors excluded)"],
                  alternative_explanations=["stratified or minimized allocation not reported",
                                            "variables derived from one another not recognised",
                                            "summary statistics copied between arms by error"],
                  source=source),
          Finding("info.t1.similarity_independent", "info", "info", "Table 1",
                  f"L2 lower tail under independence {p_ind:.3g} (descriptive only, not graded: "
                  "independence understates the variance of L2 and overstates the evidence).",
                  details={"L2": stat, "k": k})]
    return fs

    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    a = ap.parse_args(argv)
    print(dump(run(json.load(open(a.json, encoding="utf-8")))))


if __name__ == "__main__":
    sys.exit(main())
