"""Tier-B rarity tests: small p under an explicit stochastic null.

A small p here is NOT an infeasibility certificate. Each test states its null.
Combine several with Bonferroni (valid under arbitrary dependence), never
with Fisher's method (patients are shared across tests).

1. subgroup_underdispersion(rows)       memo section 9
   Rows of one partition into disjoint subgroups. Q = sum w_k (b_k - b_w)^2,
   p_under = F_{chi2, K-1}(Q) is conservative over any true subgroup effects
   (homogeneity is least favourable). Plug-in SEs from printed CI widths make
   it approximate.

2. rare_count(x, n, p_min)              memo section 7
   sup_{p >= p_min} P_p(X <= x) = Binom(n, p_min) CDF at x. Use for e.g. zero
   discontinuations for AEs, zero early censoring. p_min must be justified
   from the population; report a sensitivity curve when it is not.

3. carlisle_baseline(variables)         LEGACY v0 - superseded by
   baseline_table_check.py (exact F, rounding-aware, categorical); kept for
   the old "rarity.baseline" input format. Carlisle 2017 (Table 1)
   Continuous variables reported as mean (SD) by arm. Per-variable ANOVA/t
   p value, combined within trial by Stouffer. Both tails are of interest
   (too similar: p near 0 in Carlisle's inverted convention; too different).
   v0: no rounding-aware Monte Carlo, assumes independent variables;
   exclude stratification variables.
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from common import (Finding, binom_cdf, chi2_cdf, dump, infer_decimals, norm_cdf,
                    norm_ppf, rounding_cell, z_for_level)


# ------------------------------------------------------------ 1. subgroups

def _cell(v, positive=True):
    return rounding_cell(float(v), infer_decimals(str(v)), positive=positive)


def subgroup_underdispersion(label: str, rows: list[dict]) -> Finding:
    """Lower-tail Cochran Q test with the maximum-p proposition: Q is replaced
    by an upper bound of Q over the rounding cells of every printed HR and CI
    endpoint, so the reported p is the largest p consistent with the print."""
    bs, ws, cells = [], [], []
    for r in rows:
        if any(r.get(k) in (None, "NC", "NR") for k in ("hr", "lo", "hi")):
            continue
        z = z_for_level(float(r.get("level", 95)))
        b = math.log(float(r["hr"]))
        s = (math.log(float(r["hi"])) - math.log(float(r["lo"]))) / (2 * z)
        if s <= 0:
            continue
        bs.append(b)
        ws.append(1 / s**2)
        H, L_, U = _cell(r["hr"]), _cell(r["lo"]), _cell(r["hi"])
        s_min = (math.log(U[0]) - math.log(L_[1])) / (2 * z)
        cells.append((math.log(H[0]), math.log(H[1]), (1 / s_min**2) if s_min > 0 else float("inf")))
    K = len(bs)
    if K < 2:
        return Finding("B.subgroup_underdispersion", "B", "not_applicable", label,
                       "Fewer than two usable subgroup rows.")
    bw = sum(w * b for w, b in zip(ws, bs)) / sum(ws)
    Q = sum(w * (b - bw) ** 2 for w, b in zip(ws, bs))
    p_print = chi2_cdf(Q, K - 1)
    # Q = min_c sum w (b - c)^2  =>  sup_box Q <= min_c sum w_max max_b (b - c)^2 (convex in c)
    if any(math.isinf(c[2]) for c in cells):
        Qsup = float("inf")
    else:
        f = lambda c: sum(w * max((lo - c) ** 2, (hi - c) ** 2) for lo, hi, w in cells)
        a, bb = min(c[0] for c in cells), max(c[1] for c in cells)
        g = (math.sqrt(5) - 1) / 2
        for _ in range(200):
            c1, c2 = bb - g * (bb - a), a + g * (bb - a)
            if f(c1) <= f(c2):
                bb = c2
            else:
                a = c1
        Qsup = f((a + bb) / 2)
    p = 1.0 if math.isinf(Qsup) else chi2_cdf(Qsup, K - 1)
    return Finding("B.subgroup_underdispersion", "B", "pass" if p >= 0.01 else "flag",
                   label, f"Q={Q:.5f} on {K-1} df (lower-tail p={p_print:.4g} at printed values); "
                   f"max-p over rounding cells = {p:.4g} (Q <= {Qsup:.4g})",
                   p_value=p, details={"Q": Q, "Q_sup": Qsup, "df": K - 1, "p_printed": p_print},
                   assumptions=["approximately normal log-HR estimates",
                                "independent disjoint subgroups",
                                "SE from printed CI width; max-p over the rounding cells of HR and CI"])


# ------------------------------------------------------------ 2. rare count

def rare_count(label: str, x: int, n: int, p_min: float,
               sensitivity=(0.01, 0.02, 0.05)) -> Finding:
    p = binom_cdf(x, n, p_min)
    sens = {str(q): binom_cdf(x, n, q) for q in sensitivity}
    return Finding("B.rare_count", "B", "pass" if p >= 0.01 else "flag", label,
                   f"P(X <= {x} | n={n}, p={p_min}) = {p:.4g}",
                   p_value=p, details={"sensitivity": sens},
                   assumptions=[f"independent Bernoulli with probability >= {p_min}",
                                "count definition, denominator and horizon match "
                                "the reference rate"])


# ------------------------------------------------------- 3. Carlisle baseline

def _t_p(m1, s1, n1, m2, s2, n2):
    """Two-sided Welch-free pooled t p value via normal approx for large df,
    exact Student t would need a t CDF; for n>=30 per arm the normal is fine."""
    sp2 = ((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2)
    se = math.sqrt(sp2 * (1 / n1 + 1 / n2))
    if se == 0:
        return 1.0 if m1 == m2 else 0.0
    t = (m1 - m2) / se
    return 2 * (1 - norm_cdf(abs(t)))


def carlisle_baseline(label: str, variables: list[dict]) -> list[Finding]:
    """variables: [{"name": "age", "arms": [{"mean":..,"sd":..,"n":..}, ...],
                    "stratified": false, "summary": "sd"|"sem"}]"""
    zs, used = [], []
    for v in variables:
        if v.get("stratified"):
            continue
        a = v["arms"]
        if len(a) != 2:
            continue  # v0: two-arm only
        sds = []
        for arm in a:
            sd = float(arm["sd"])
            if v.get("summary") == "sem":
                sd *= math.sqrt(arm["n"])
            sds.append(sd)
        p = _t_p(float(a[0]["mean"]), sds[0], a[0]["n"],
                 float(a[1]["mean"]), sds[1], a[1]["n"])
        p = min(max(p, 1e-300), 1 - 1e-16)
        zs.append(norm_ppf(1 - p))   # large z = too different
        used.append((v["name"], p))
    if not zs:
        return [Finding("B.carlisle", "B", "not_applicable", label,
                        "No unstratified two-arm continuous baseline variables.")]
    Z = sum(zs) / math.sqrt(len(zs))
    p_similar = norm_cdf(Z)          # small = means too similar
    p_different = 1 - norm_cdf(Z)    # small = means too different
    p2 = min(1.0, 2 * min(p_similar, p_different))
    return [Finding("B.carlisle", "B", "pass" if p2 >= 1e-3 else "flag", label,
                    f"Stouffer over {len(zs)} variables: p(too similar)={p_similar:.3g}, "
                    f"p(too different)={p_different:.3g}",
                    p_value=p2, details={"per_variable_p": used},
                    assumptions=["independent baseline variables",
                                 "random allocation without stratification on these",
                                 "normal approximation to t (v0); no rounding Monte Carlo"],
                    alternative_explanations=["SD/SEM mislabelled",
                                              "correlated variables",
                                              "stratified or minimised allocation"])]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json", help="{'subgroups': {label: rows}, 'rare_counts': [...],"
                                 " 'baseline': [...]}")
    a = ap.parse_args(argv)
    spec = json.load(open(a.json, encoding="utf-8"))
    out = [subgroup_underdispersion(k, v) for k, v in spec.get("subgroups", {}).items()]
    out += [rare_count(**r) for r in spec.get("rare_counts", [])]
    if spec.get("baseline"):
        out += carlisle_baseline("Table 1", spec["baseline"])
    print(dump(out))


if __name__ == "__main__":
    sys.exit(main())
