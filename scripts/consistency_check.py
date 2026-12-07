"""Arithmetic consistency of counts printed across a paper (Tier A).

These are the cheapest checks and catch most honest errors (typos, wrong
denominators) as well as careless fabrication.

Input:
  {"counts": [{"label": "OS deaths durvalumab (Fig 3A)", "num": 136,
               "den": 553, "pct": "25.5"}],
   "pct_only": [{"label": "...", "pct": "15.5", "den": 533}],
   "partitions": [{"label": "OS / Age", "overall": {"events": 126, "n": 210},
                   "rows": [{"sub": "<=60", "events": 58, "n": 100}, ...],
                   "exhaustive": true}],
   "cross_refs": [{"label": "deaths durvalumab", "values": {"text p7": 136,
                   "Fig 3A": 136, "Table S4": 136}}]}

Checks
  A.cons.pct        printed pct consistent with num/den (rounding-aware)
  A.cons.grim_pct   printed pct attainable by some integer numerator for den
                    (GRIM for percentages, Brown & Heathers 2016)
  A.cons.partition  subgroup events and n sum to overall when the partition
                    is exhaustive (fail) or at most overall when 'Unknown'
                    rows may be missing (flag)
  A.cons.cross_ref  the same quantity printed identically everywhere
  A.cons.rate       incidence rate = events / person-time x per (rounding-aware)
  A.cons.rate_ci    log-normal (Wald on log rate) CI width implies the event
                    count: log(U/L) = 2 z / sqrt(events); flags when no integer
                    count near the printed one fits (exact Poisson CIs differ:
                    give "ci_method": "exact" to skip)

  A.cons.test_stat  reported test statistic recomputed from the printed table
                    or summary data (chi-square with/without Yates; pooled or
                    Welch t from mean/SD/n); the reported p must match the
                    reported statistic (statcheck-style)

  "tests": [{"label": "2-y survival", "type": "chi2", "table": [[8, 34], [23, 19]],
             "stat": "11.503", "p": "0.001"},
            {"label": "age", "type": "t", "groups": [{"mean": "62.23", "sd": "5.76", "n": 42},
             {"mean": "63.07", "sd": "6.21", "n": 42}], "stat": "0.643", "p": "0.522"}]

  "rates": [{"label": "HF incidence, intervention", "events": 9,
             "person_time": "314.47", "rate": "2.77", "per": 100,
             "lo": "1.44", "hi": "5.32", "ci_method": "lognormal"}]
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from fractions import Fraction
from common import Finding, dump, infer_decimals, rounding_cell, rounding_cell_exact, BOUNDARY_GUARD


def _pct_cell(pct):
    txt = str(pct)
    return rounding_cell(float(txt), infer_decimals(txt))


def pct_consistent(num: int, den: int, pct) -> bool:
    lo, hi = _pct_cell(pct)
    v = 100.0 * num / den
    return lo - 1e-9 <= v <= hi + 1e-9


def grim_pct(den: int, pct):
    """Integer numerators k with 100 k/den inside the rounding cell."""
    lo, hi = _pct_cell(pct)
    kmin = math.ceil(lo * den / 100 - 1e-9)
    kmax = math.floor(hi * den / 100 + 1e-9)
    return [k for k in range(max(kmin, 0), min(kmax, den) + 1)]


def _chi2(table, yates=False):
    rows = [r for r in table if sum(r) > 0]
    col = [sum(r[j] for r in rows) for j in range(len(rows[0]))]
    N = sum(col)
    X2 = 0.0
    for r in rows:
        rs = sum(r)
        for j, o in enumerate(r):
            e = rs * col[j] / N
            d = abs(o - e)
            if yates:
                d = max(d - 0.5, 0)
            X2 += d * d / e if e > 0 else 0
    return X2, (len(rows) - 1) * (len(col) - 1)


def _fisher2x2(tb):
    """Two-sided Fisher exact p (sum of probabilities <= observed)."""
    (a, b), (c, d) = tb
    r1, c1, n = a + b, a + c, a + b + c + d
    def pr(x):
        return math.exp(math.lgamma(r1 + 1) + math.lgamma(n - r1 + 1) + math.lgamma(c1 + 1)
                        + math.lgamma(n - c1 + 1) - math.lgamma(n + 1) - math.lgamma(x + 1)
                        - math.lgamma(r1 - x + 1) - math.lgamma(c1 - x + 1) - math.lgamma(n - r1 - c1 + x + 1))
    p0 = pr(a)
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= p0 * (1 + 1e-7)))


def _p_only(tst):
    """Reported p without a statistic: recompute the p range over the rounding
    cells of the summary data (t) or exactly from counts (chi-square, with and
    without Yates) and check the printed p is attainable."""
    from common import chi2_cdf, t_sf2
    lab = tst.get("label", "?")
    ptxt = str(tst["p"]).replace(" ", "")
    if ptxt.startswith("<"):
        p_lo, p_hi = 0.0, float(ptxt[1:])
    else:
        p_lo, p_hi = rounding_cell(float(ptxt), infer_decimals(ptxt))
    cands = {}
    if tst["type"] == "chi2":
        for nm, y in (("Pearson", False), ("Yates", True)):
            X, df = _chi2(tst["table"], y)
            if nm == "Yates" and df != 1:
                continue
            q = 1 - chi2_cdf(X, df)
            cands[nm] = (q, q)
        tb = tst["table"]
        if len(tb) == 2 and len(tb[0]) == 2 and sum(map(sum, tb)) <= 2000:
            q = _fisher2x2(tb)
            cands["Fisher exact"] = (q, q)
    else:  # t from mean/SD/n, rounding-aware range of the pooled-t p value
        g = tst["groups"]
        ms = [rounding_cell(float(x["mean"]), infer_decimals(str(x["mean"]))) for x in g]
        sds = [rounding_cell(float(x["sd"]), infer_decimals(str(x["sd"]))) for x in g]
        n = [x["n"] for x in g]
        dmin = max(0.0, max(ms[0][0] - ms[1][1], ms[1][0] - ms[0][1]))
        dmax = max(abs(ms[0][1] - ms[1][0]), abs(ms[1][1] - ms[0][0]))
        def tval(d, s0, s1):
            sp2 = ((n[0]-1)*s0**2 + (n[1]-1)*s1**2) / (n[0]+n[1]-2)
            return d / math.sqrt(sp2 * (1/n[0] + 1/n[1]))
        tmin = tval(dmin, sds[0][1], sds[1][1])
        tmax = tval(dmax, max(sds[0][0], 1e-9), max(sds[1][0], 1e-9))
        df = n[0] + n[1] - 2
        cands["pooled t (rounding range)"] = (t_sf2(tmax, df), t_sf2(tmin, df))
    ok = [k for k, (a, b) in cands.items() if a - 1e-9 <= p_hi and p_lo <= b + 1e-9]
    det = {k: [round(a, 5), round(b, 5)] for k, (a, b) in cands.items()}
    if ok:
        return [Finding("A.cons.test_p", "A", "pass", lab,
                        f"Printed p {tst['p']} attainable ({', '.join(ok)}).", details=det)]
    return [Finding("A.cons.test_p", "A", "fail", lab,
                    f"Printed p {tst['p']} not attainable from the printed data: {det}.",
                    details=det, source=tst.get("source"),
                    alternative_explanations=["different test (e.g. Fisher exact, Welch, nonparametric)",
                                              "different denominators", "typo in the p value"])]


def _test_stat(tst):
    from common import chi2_cdf, t_sf2
    if tst.get("stat") is None:
        return _p_only(tst)
    lab = tst.get("label", "?")
    rep = float(str(tst["stat"]).replace(",", ""))
    dec = infer_decimals(str(tst["stat"]))
    lo, hi = rounding_cell(rep, dec)
    cands = {}
    if tst["type"] == "chi2":
        X, df = _chi2(tst["table"])
        cands["Pearson"] = (X, df)
        if df == 1:
            cands["Yates"] = (_chi2(tst["table"], True)[0], 1)
    elif tst["type"] == "t":
        g = tst["groups"]
        m = [float(x["mean"]) for x in g]; sd = [float(x["sd"]) for x in g]; n = [x["n"] for x in g]
        sp2 = ((n[0]-1)*sd[0]**2 + (n[1]-1)*sd[1]**2) / (n[0]+n[1]-2)
        cands["pooled"] = (abs(m[0]-m[1]) / math.sqrt(sp2*(1/n[0]+1/n[1])), n[0]+n[1]-2)
        se2 = sd[0]**2/n[0] + sd[1]**2/n[1]
        dfw = se2**2 / ((sd[0]**2/n[0])**2/(n[0]-1) + (sd[1]**2/n[1])**2/(n[1]-1))
        cands["Welch"] = (abs(m[0]-m[1]) / math.sqrt(se2), dfw)
    # summary data are themselves rounded: allow 2% relative slack on t
    slack = 0.02 * abs(rep) if tst["type"] == "t" else 0.0
    match = [k for k, (v, _) in cands.items() if lo - slack - 1e-9 <= v <= hi + slack + 1e-9]
    out = []
    det = {k: round(v, 4) for k, (v, _) in cands.items()}
    if match:
        out.append(Finding("A.cons.test_stat", "A", "pass", lab,
                           f"Reported {tst['stat']} reproduced ({', '.join(match)}).", details=det))
    else:
        alt = []
        for k, (v, _) in cands.items():
            for f in (10, 100, 1000):
                if abs(rep / f - v) < 10 ** (-dec) * 0.5 / f + 1e-3 * v:
                    alt.append(f"{k} {v:.3f} = printed value / {f} (decimal point dropped?)")
        out.append(Finding("A.cons.test_stat", "A", "fail", lab,
                           f"Reported statistic {tst['stat']} not reproduced; recomputed {det}.",
                           details=det, alternative_explanations=alt + [
                               "different test or continuity correction", "different denominators"],
                           source=tst.get("source")))
    if tst.get("p") is not None:
        k0 = match[0] if match else next(iter(cands))
        v, df = cands[k0] if not match else (rep, cands[match[0]][1])
        p = (1 - chi2_cdf(v, df)) if tst["type"] == "chi2" else t_sf2(v, df)
        ptxt = str(tst["p"]).replace(" ", "")
        if ptxt.startswith("<"):
            ok = p < float(ptxt[1:]) * 1.0001
        else:
            pl, ph = rounding_cell(float(ptxt), infer_decimals(ptxt))
            ok = pl - 1e-9 <= p <= ph + 1e-9 or (p < 0.001 and float(ptxt) <= 0.001)
        out.append(Finding("A.cons.test_p", "A" if ok or match else "C", "pass" if ok else ("fail" if match else "flag"),
                           lab, f"p from statistic = {p:.4g}; printed {tst['p']}."))
    return out


def _ratio(rr):
    """Risk ratio / odds ratio with Wald (log) CI recomputed from 2x2 counts.
    {"label", "type": "rr"|"or", "a": events exp, "n1": n exp, "b": events ctl,
     "n0": n ctl, "est": "1.47", "lo": "0.94", "hi": "2.31", "exposed": "exp"|"ctl"}"""
    lab = rr.get("label", "?")
    a, n1, b, n0 = rr["a"], rr["n1"], rr["b"], rr["n0"]
    if rr.get("exposed") == "ctl":
        a, n1, b, n0 = b, n0, a, n1
    if rr["type"] == "rr":
        est = (a / n1) / (b / n0)
        se = math.sqrt(1 / a - 1 / n1 + 1 / b - 1 / n0)
    else:
        est = (a * (n0 - b)) / (b * (n1 - a))
        se = math.sqrt(1 / a + 1 / (n1 - a) + 1 / b + 1 / (n0 - b))
    z = 1.959963984540054
    vals = {"est": est, "lo": est * math.exp(-z * se), "hi": est * math.exp(z * se)}
    bad = []
    for k in ("est", "lo", "hi"):
        if rr.get(k) is None:
            continue
        lo_c, hi_c = rounding_cell(float(rr[k]), infer_decimals(str(rr[k])))
        if not lo_c - 1e-9 <= vals[k] <= hi_c + 1e-9:
            bad.append(f"{k} printed {rr[k]} vs {vals[k]:.4f}")
    if not bad:
        return [Finding("A.cons.ratio", "A", "pass", lab, f"{rr['type'].upper()} and CI reproduced from counts.")]
    est_bad = any(x.startswith("est") for x in bad)
    return [Finding("A.cons.ratio" if est_bad else "C.cons.ratio_ci", "A" if est_bad else "C",
                    "fail" if est_bad else "flag", lab, "; ".join(bad),
                    alternative_explanations=["adjusted or stratified estimate", "exact / score CI",
                                              "different denominators"])]


def _beta_ppf(q, a, b):
    from common import betainc
    lo, hi = 0.0, 1.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if betainc(a, b, mid) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def prop_ci_methods(x: int, n: int, level: float = 95.0) -> dict:
    """CI limits for a binomial proportion under the conventions in use."""
    from common import z_for_level
    z = z_for_level(level)
    a = 1 - level / 100
    p = x / n
    out = {}
    h = z * math.sqrt(p * (1 - p) / n)
    out["wald"] = (max(0.0, p - h), min(1.0, p + h))
    hc = h + 1 / (2 * n)
    out["wald_cc"] = (max(0.0, p - hc), min(1.0, p + hc))
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    w = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    out["wilson"] = (max(0.0, c - w), min(1.0, c + w))
    # Wilson with continuity correction (Newcombe 1998)
    def wcc(sign):
        if (sign < 0 and x == 0) or (sign > 0 and x == n):
            return 0.0 if sign < 0 else 1.0
        num = 2 * n * p + z * z + sign * (1 + z * math.sqrt(z * z + sign * (-2) - 1 / n
                                                            + 4 * p * (n * (1 - p) - sign * (-1))))
        val = num / (2 * (n + z * z))
        return min(1.0, max(0.0, val))
    try:
        lo = (2 * n * p + z * z - 1 - z * math.sqrt(z * z - 2 - 1 / n + 4 * p * (n * (1 - p) + 1))) / (2 * (n + z * z))
        hi = (2 * n * p + z * z + 1 + z * math.sqrt(z * z + 2 - 1 / n + 4 * p * (n * (1 - p) - 1))) / (2 * (n + z * z))
        out["wilson_cc"] = (0.0 if x == 0 else max(0.0, lo), 1.0 if x == n else min(1.0, hi))
    except ValueError:
        pass
    nt = n + z * z
    pt = (x + z * z / 2) / nt
    ha = z * math.sqrt(pt * (1 - pt) / nt)
    out["agresti_coull"] = (max(0.0, pt - ha), min(1.0, pt + ha))
    out["clopper_pearson"] = (0.0 if x == 0 else _beta_ppf(a / 2, x, n - x + 1),
                              1.0 if x == n else _beta_ppf(1 - a / 2, x + 1, n - x))
    out["jeffreys"] = (0.0 if x == 0 else _beta_ppf(a / 2, x + 0.5, n - x + 0.5),
                       1.0 if x == n else _beta_ppf(1 - a / 2, x + 0.5, n - x + 0.5))
    return out


def _prop_ci(pc):
    """A.cons.prop_ci: printed CI of x/n must match at least one standard
    binomial CI convention (Wald +- cc, Wilson +- cc, Agresti-Coull,
    Clopper-Pearson, Jeffreys) within the printed rounding cells."""
    lab = pc.get("label", "?")
    x, n = int(pc["x"]), int(pc["n"])
    scale = 100.0 if pc.get("unit", "%") == "%" else 1.0
    def cell(t, widen=0.0):
        d = infer_decimals(str(t))
        h = 0.5 * 10 ** -d * (1 + 2 * widen)
        v = float(t)
        return ((v - h) / scale, (v + h) / scale)
    meths = prop_ci_methods(x, n, float(pc.get("level", 95)))
    def ok(w):
        L, U = cell(pc["lo"], w), cell(pc["hi"], w)
        return [m for m, (a, b) in meths.items() if L[0] - 1e-12 <= a <= L[1] + 1e-12 and U[0] - 1e-12 <= b <= U[1] + 1e-12]
    good = ok(0.0)
    det = {m: [round(a * scale, 2), round(b * scale, 2)] for m, (a, b) in meths.items()}
    if good:
        return [Finding("A.cons.prop_ci", "A", "pass", lab, f"CI matches {', '.join(good)}.", details=det)]
    near = ok(0.1)
    return [Finding("A.cons.prop_ci", "A", "cannot_determine" if near else "fail", lab,
                    f"CI ({pc['lo']}, {pc['hi']}) for {x}/{n} matches no binomial CI convention "
                    f"(Wald, Wilson, with/without continuity correction, Agresti-Coull, Clopper-Pearson, "
                    f"Jeffreys): {det}" + (" - but does within 0.1 of the last digit" if near else "."),
                    details=det, source=pc.get("source"), exact=False,
                    alternative_explanations=["CI of another quantity", "typo", "different denominator"])]


def _pooled(pm):
    """Overall (mean, SD) of a population that is the disjoint union of
    components with printed (n, mean, SD). Exact rounding boxes; the SD range
    ignores the coupling through the overall mean (conservative)."""
    from itertools import product
    lab = pm.get("label", "?")
    comps = pm["components"]
    ns = [int(c["n"]) for c in comps]
    N = sum(ns)
    mb = [rounding_cell_exact(str(c["mean"])) for c in comps]
    sb = [rounding_cell_exact(str(c["sd"])) for c in comps] if all(c.get("sd") is not None for c in comps) else None
    out = []
    M_lo = sum(n * b[0] for n, b in zip(ns, mb)) / N
    M_hi = sum(n * b[1] for n, b in zip(ns, mb)) / N
    o = pm["overall"]
    om = rounding_cell_exact(str(o["mean"]))
    prem = "stated" if pm.get("union_stated", True) else "inferred"
    alts = ["overall column has missing values / different n", "components are not a disjoint partition",
            "different measurement time or assay", "typographical error"]
    gap = max(om[0] - M_hi, M_lo - om[1])
    out.append(Finding("A.cons.pooled_mean", "A", "fail" if gap > BOUNDARY_GUARD else "pass", lab,
                       (f"Components force overall mean in [{float(M_lo):.4g}, {float(M_hi):.4g}]; printed {o['mean']}."),
                       margin=-float(gap), exact=True, source=pm.get("source"),
                       premise=prem if gap > BOUNDARY_GUARD else "none",
                       assumptions=["overall = disjoint union of the components, same variable"],
                       alternative_explanations=alts))
    if sb is None or o.get("sd") is None:
        return out
    W_lo = sum((n - 1) * b[0] ** 2 for n, b in zip(ns, sb))
    W_hi = sum((n - 1) * b[1] ** 2 for n, b in zip(ns, sb))
    def ssb(ms):
        M = sum(n * m for n, m in zip(ns, ms)) / N
        return sum(n * (m - M) ** 2 for n, m in zip(ns, ms))
    B_hi = max(ssb(v) for v in product(*mb)) if len(comps) <= 8 else None
    if len(comps) == 2:
        d = max(Fraction(0), mb[0][0] - mb[1][1], mb[1][0] - mb[0][1])
        B_lo = Fraction(ns[0] * ns[1], N) * d * d
    else:
        B_lo = Fraction(0)
    v_lo = (W_lo + B_lo) / N           # population-SD convention gives the low end
    v_hi = (W_hi + B_hi) / (N - 1)
    os_ = rounding_cell_exact(str(o["sd"]))
    lo_ok, hi_ok = float(v_lo) ** 0.5, float(v_hi) ** 0.5
    gap = max(float(os_[0]) - hi_ok, lo_ok - float(os_[1]))
    out.append(Finding("A.cons.pooled_sd", "A", "fail" if gap > BOUNDARY_GUARD else "pass", lab,
                       f"Components force overall SD in [{lo_ok:.4g}, {hi_ok:.4g}]; printed {o['sd']}.",
                       margin=-gap, exact=False, source=pm.get("source"),
                       premise=prem if gap > BOUNDARY_GUARD else "none",
                       details={"components": comps, "overall": o},
                       assumptions=["overall = disjoint union of the components, same variable",
                                    "SD divisor n-1 or n"],
                       alternative_explanations=alts))
    return out


def _common_pt(g):
    """Rows of one arm's rate table without CIs: each (events, rate per `per`)
    pins person-time to an interval. Rows over the same follow-up must share
    one PT (soft unless `shared_stated`); a composite's PT can never exceed a
    component's PT when each row uses time to its own first event (A, premise
    inferred: the paper may use total follow-up for every row, which is equal)."""
    lab = g.get("label", "?")
    per = float(g.get("per", 1000))
    iv = {}
    for r in g["rows"]:
        lo, hi = rounding_cell_exact(str(r["rate"]))
        E = int(r["events"])
        if E == 0 or hi == 0:
            continue
        iv[r["label"]] = (E * per / float(hi), E * per / float(lo) if lo > 0 else float("inf"))
    out = []
    lo = max(a for a, _ in iv.values()); hi = min(b for _, b in iv.values())
    if lo <= hi + 1e-9:
        out.append(Finding("A.cons.common_pt", "A", "pass", lab,
                           f"All {len(iv)} rows compatible with one person-time in [{lo:.1f}, {hi:.1f}]."))
    else:
        tier = "A" if g.get("shared_stated") else "C"
        out.append(Finding(f"{tier}.cons.common_pt", tier, "fail", lab,
                           f"No single person-time fits all rows (needs >= {lo:.1f} and <= {hi:.1f}): "
                           + "; ".join(f"{k} [{a:.0f}, {b:.0f}]" for k, (a, b) in iv.items()),
                           source=g.get("source"), premise="stated",
                           alternative_explanations=["rows use time to their own first event"]))
    for comp, parts in (g.get("nesting") or {}).items():
        if comp not in iv:
            continue
        for p in parts:
            if p in iv and iv[comp][0] > iv[p][1] + 1e-9:
                out.append(Finding("A.cons.pt_nesting", "A", "fail", f"{lab}: {comp} vs {p}",
                                   f"Composite '{comp}' needs PT >= {iv[comp][0]:.1f} but component '{p}' "
                                   f"allows at most {iv[p][1]:.1f}; time to first composite event cannot "
                                   "exceed time to first component event.", premise="inferred",
                                   source=g.get("source"),
                                   assumptions=["PT is time at risk (to the row's own first event or to end of follow-up)"],
                                   alternative_explanations=["rate denominators from different populations"]))
    return out


def _nnt(x):
    """Number needed to treat printed beside two rates (percent): NNT = 1/|p1-p0|,
    rounded up (convention) or to nearest; checked over the rates' rounding cells."""
    lab = x.get("label", "?")
    a = rounding_cell_exact(str(x["p1"])); b = rounding_cell_exact(str(x["p0"]))
    dmin = max(Fraction(0), a[0] - b[1], b[0] - a[1]); dmax = max(abs(a[1] - b[0]), abs(b[1] - a[0]))
    nnt = abs(int(str(x["nnt"]).replace("−", "-")))
    if dmin == 0:
        return []
    lo, hi = 100 / float(dmax), 100 / float(dmin)       # attainable 1/ARD
    ok = (math.floor(lo) <= nnt <= math.ceil(hi))
    return [Finding("A.cons.nnt", "A", "pass" if ok else "fail", lab,
                    f"1/|{x['p1']}% - {x['p0']}%| lies in [{lo:.2f}, {hi:.2f}]; printed NNT {x['nnt']}.",
                    source=x.get("source"), premise="inferred" if not ok else "none",
                    assumptions=["NNT computed from the two printed rates"],
                    alternative_explanations=["NNT from model-based (adjusted) risk difference"])]


def run(spec: dict) -> list[Finding]:
    out: list[Finding] = []
    for c in spec.get("counts", []):
        lab, num, den, pct = c.get("label", "?"), c["num"], c["den"], c["pct"]
        if num > den:
            out.append(Finding("A.cons.num_le_den", "A", "fail", lab,
                               f"Numerator {num} > denominator {den}.",
                               source=c.get("source")))
            continue
        if pct_consistent(num, den, pct):
            out.append(Finding("A.cons.pct", "A", "pass", lab,
                               f"{num}/{den} = {100*num/den:.3f}% matches {pct}%."))
        else:
            alt = []
            # suggest likely typo: which nearby denominators/numerators fit?
            for d in c.get("candidate_dens", []):
                if pct_consistent(num, d, pct):
                    alt.append(f"denominator {d} fits ({100*num/d:.2f}%)")
            ks = grim_pct(den, pct)
            if ks:
                alt.append(f"numerator(s) {ks} fit the printed % with den {den}")
            out.append(Finding("A.cons.pct", "A", "fail", lab,
                               f"{num}/{den} = {100*num/den:.3f}% but printed {pct}%.",
                               alternative_explanations=alt + ["typographical error"],
                               source=c.get("source")))
    for c in spec.get("pct_only", []):
        lab, den, pct = c.get("label", "?"), c["den"], c["pct"]
        ks = grim_pct(den, pct)
        if not ks:
            out.append(Finding("A.cons.grim_pct", "A", "fail", lab,
                               f"No integer count out of {den} gives {pct}%.",
                               source=c.get("source")))
        else:
            out.append(Finding("A.cons.grim_pct", "A", "pass", lab,
                               f"{pct}% of {den} attainable (count in {ks})."))
    for p in spec.get("partitions", []):
        lab = p.get("label", "?")
        ov = p["overall"]
        exhaustive = p.get("exhaustive", True)
        for key in ("events", "n"):
            if key not in ov or any(key not in r or r[key] is None for r in p["rows"]):
                continue
            tot = sum(r[key] for r in p["rows"])
            if tot == ov[key]:
                out.append(Finding("A.cons.partition", "A", "pass", lab,
                                   f"Subgroup {key} sum to overall ({tot})."))
            elif exhaustive or tot > ov[key]:
                out.append(Finding("A.cons.partition", "A", "fail", lab,
                                   f"Subgroup {key} sum to {tot}, overall is {ov[key]}.",
                                   margin=-(abs(tot - ov[key])), source=p.get("source"),
                                   alternative_explanations=["missing-category row omitted",
                                                             "different analysis population"]))
            else:
                # expected when categories are missing; recorded, not a signal
                out.append(Finding("info.cons.partition_nonexhaustive", "info", "flag", lab,
                                   f"Subgroup {key} sum to {tot} < overall {ov[key]} "
                                   "(partition declared non-exhaustive)."))
        for r in p["rows"]:
            if r.get("events") is not None and r.get("n") is not None and r["events"] > r["n"]:
                out.append(Finding("A.cons.events_le_n", "A", "fail",
                                   f"{lab} / {r.get('sub')}",
                                   f"Events {r['events']} exceed n {r['n']}."))
    for tst in spec.get("tests", []):
        out += _test_stat(tst)
    # many reported p = 1.0000 (or >= 0.9999) is itself improbable for p values
    # computed from raw continuous data (P(p >= 0.99995) = 5e-5 under the null)
    exact_one = [t for t in spec.get("tests", []) if t.get("type") == "t" and t.get("p") is not None
                 and not str(t["p"]).startswith("<") and float(str(t["p"])) >= 0.99995
                 and infer_decimals(str(t["p"])) >= 4]
    n4 = [t for t in spec.get("tests", []) if t.get("type") == "t" and t.get("p") is not None
          and infer_decimals(str(t["p"]).lstrip("<")) >= 4]
    if exact_one and n4:
        from common import binom_cdf
        k = len(exact_one)
        pv = 1 - binom_cdf(k - 1, len(n4), 5e-5)
        out.append(Finding("B.cons.p_equals_one", "B", "flag" if pv < 1e-3 else "pass",
                           f"{k} of {len(n4)} continuous comparisons",
                           f"{k} of {len(n4)} four-decimal p values for continuous variables are "
                           f"printed as 1.0000; P = {pv:.2g} if they were computed from raw data.",
                           p_value=pv, details={"items": [t.get("label") for t in exact_one]},
                           alternative_explanations=["p values computed from rounded summary statistics",
                                                     "identical means are real (e.g. integer scales)"]))
    for rr in spec.get("ratios", []):
        out += _ratio(rr)
    for r in spec.get("rates", []):
        lab = r.get("label", "?")
        pt_lo, pt_hi = rounding_cell(float(r["person_time"]), infer_decimals(str(r["person_time"])))
        per = float(r.get("per", 100))
        lo_r, hi_r = rounding_cell(float(r["rate"]), infer_decimals(str(r["rate"])))
        rmin, rmax = r["events"] / pt_hi * per, r["events"] / pt_lo * per
        if rmax < lo_r - 1e-12 or rmin > hi_r + 1e-12:
            implied_pt = r["events"] / float(r["rate"]) * per
            out.append(Finding("A.cons.rate", "A", "fail", lab,
                               f"{r['events']}/{r['person_time']} x {per:g} = "
                               f"{r['events']/float(r['person_time'])*per:.3f}, printed {r['rate']}.",
                               details={"implied_person_time": round(implied_pt, 2)},
                               alternative_explanations=["rate computed with another endpoint's person-time",
                                                         "typographical error"], source=r.get("source")))
        else:
            out.append(Finding("A.cons.rate", "A", "pass", lab, "Rate consistent with events/person-time."))
        if r.get("lo") and r.get("hi") and r.get("ci_method", "lognormal") == "lognormal" and r["events"] > 0:
            z = 1.959963984540054
            L1, L2 = rounding_cell(float(r["lo"]), infer_decimals(str(r["lo"])))
            U1, U2 = rounding_cell(float(r["hi"]), infer_decimals(str(r["hi"])))
            wmin, wmax = math.log(U1 / L2), math.log(U2 / L1)
            dmin, dmax = (2 * z / wmax) ** 2, (2 * z / wmin) ** 2
            ok = dmin - 1e-9 <= r["events"] <= dmax + 1e-9
            out.append(Finding("A.cons.rate_ci", "C" if not ok else "A", "flag" if not ok else "pass", lab,
                               f"Log-normal CI width implies {dmin:.1f}-{dmax:.1f} events; printed {r['events']}.",
                               assumptions=["CI = rate x exp(+-z/sqrt(events))"]))
    for sm in spec.get("subset_means", []):
        # whole population (n, mean) and a subset (n_s, mean_s) of it, values in
        # [lo, hi]: the complement's mean must also lie in [lo, hi]
        lab = sm.get("label", "?")
        n, ns = int(sm["n"]), int(sm["n_subset"])
        a, b = (float(x) if x is not None else None for x in sm.get("bounds", [0, None]))
        m_lo, m_hi = rounding_cell(float(sm["mean"]), infer_decimals(str(sm["mean"])))
        s_lo, s_hi = rounding_cell(float(sm["mean_subset"]), infer_decimals(str(sm["mean_subset"])))
        if ns >= n:
            continue
        r_min = (n * m_lo - ns * s_hi) / (n - ns)
        r_max = (n * m_hi - ns * s_lo) / (n - ns)
        bad = (a is not None and r_max < a) or (b is not None and r_min > b)
        out.append(Finding("A.cons.subset_mean", "A", "fail" if bad else "pass", lab,
                           (f"Subset of {ns} with mean {sm['mean_subset']} inside {n} with mean {sm['mean']} "
                            f"forces the other {n-ns} to average between {r_min:.2f} and {r_max:.2f}, "
                            f"outside the possible range [{a}, {b}].") if bad else
                           f"Complement mean in [{r_min:.2f}, {r_max:.2f}].",
                           exact=False, source=sm.get("source"), premise="stated" if bad else "none",
                           assumptions=["the subset's values are the same measurements as the full table's"],
                           alternative_explanations=["different measurement time or assay",
                                                     "the 'baseline' column is not a subset of Table 1"]))
    for pc in spec.get("prop_cis", []):
        out += _prop_ci(pc)
    for pm in spec.get("pooled_moments", []):
        out += _pooled(pm)
    for g in spec.get("common_pt", []):
        out += _common_pt(g)
    for x in spec.get("nnt", []):
        out += _nnt(x)
    for x in spec.get("cross_refs", []):
        vals = x["values"]
        if len(set(map(str, vals.values()))) > 1:
            out.append(Finding("A.cons.cross_ref", "A", "fail", x.get("label", "?"),
                               f"Same quantity printed differently: {vals}",
                               alternative_explanations=["different data cuts",
                                                         "typographical error"]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    a = ap.parse_args(argv)
    print(dump(run(json.load(open(a.json, encoding="utf-8")))))


if __name__ == "__main__":
    sys.exit(main())
