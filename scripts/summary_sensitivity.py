"""Exploratory analyses. No output here contributes to the operational level.

See research/Sieve_review.tex for the assumptions. Python standard library only.
"""
import math
from fractions import Fraction
from itertools import product
from statistics import NormalDist

from common import rounding_cell_exact, betainc


def partial_conjunction(families, r):
    """Test whether at least r prespecified family nulls are false.

    Pass one valid p per family, None for a planned but unassessable family.
    Never pass A/C findings or several checks on the same claim as families.
    """
    m = len(families)
    if not isinstance(r, int) or not 1 <= r <= m:
        raise ValueError("r must be an integer from 1 to the family count")
    ps = [1 if p is None else p for p in families.values()]
    if any(not 0 <= p <= 1 for p in ps):
        raise ValueError("invalid family p")
    return min(1, (m-r+1)*sorted(ps)[r-1])


def balance(table):
    """One-sided, rounding-conservative normal scores for excessive balance."""
    ns = table["n"]
    k = len(ns)
    if not 2 <= k <= 10 or min(ns) < 2:
        raise ValueError("need 2-10 arms and n >= 2")
    scores = []
    for v in table["variables"]:
        if v.get("type", "continuous") != "continuous" or v.get("stratified"):
            continue
        vals = v["values"]
        if (len(vals) != k or v.get("summary", "sd") != "sd"
                or v.get("n", ns) != ns or any(x.get("n", n) != n for x, n in zip(vals, ns))):
            raise ValueError("requires common participants and unadjusted SDs")
        if not all(isinstance(x[key], str) for x in vals for key in ("mean", "sd")):
            raise ValueError("printed strings required for balance")
        boxes = [rounding_cell_exact(x["mean"]) for x in vals]
        low = [max(0, rounding_cell_exact(x["sd"])[0]) for x in vals]
        within = sum((n-1)*s*s for n, s in zip(ns, low))
        if not within:
            raise ValueError("pooled variance may vanish")
        def ss(means):
            mean = sum(n*m for n, m in zip(ns, means)) / sum(ns)
            return sum(n*(m-mean)**2 for n, m in zip(ns, means))
        between = max(ss(m) for m in product(*boxes))
        # F lower tail, evaluated without subtracting two near-equal numbers.
        u = betainc((k-1)/2, (sum(ns)-k)/2, float(between/(between+within)))
        if u > .5:
            sf = betainc((sum(ns)-k)/2, (k-1)/2, float(within/(between+within)))
            if sf <= 0:
                raise ValueError("F upper tail below machine range")
            scores.append(NormalDist().inv_cdf(sf))
        else:
            scores.append(-NormalDist().inv_cdf(max(1e-15, u)))
    d = len(scores)
    if not d:
        return None
    z = sum(scores) / math.sqrt(d)
    def bound(L):
        return math.exp(-max(z, 0)**2 / (2*L))
    return dict(variables=d, z_lower=z, p_independent=math.erfc(z/math.sqrt(2))/2,
                L_at_05=max(z, 0)**2/(2*math.log(20)),
                p_upper={str(L): bound(L) for L in sorted({1, min(2,d), min(4,d), d})})


def landmark(arm, lm, aligned=False, *, reported=False):
    """Outer bounds after the landmark. R(t-) alone does not give R(t+)."""
    r = arm["risk_table"]
    times, risk = r["times"], r["at_risk"]
    n = arm["n_randomized"]
    i = times.index(lm["t"])
    if (arm.get("time_varying_group") or arm.get("delayed_entry") or n <= 0
            or len(times) != len(risk) or times[0] != 0 or risk[0] != n
            or any(a >= b for a,b in zip(times, times[1:]))
            or any(type(x) != int or x < 0 for x in risk)
            or any(a < b for a,b in zip(risk, risk[1:]))
            or lm.get("estimator", arm.get("estimator", "km")) != "km"):
        raise ValueError("requires a fixed KM cohort with monotone risk table from t=0")
    if not reported and not isinstance(lm["S"], str):
        raise ValueError("printed S required")
    scale = lm.get("scale", arm.get("scale", "percent"))
    if scale not in ("percent", "probability", "proportion"):
        raise ValueError("unknown survival scale")
    unit = 100 if scale == "percent" else 1
    a,b = (Fraction(str(lm["S"])),)*2 if reported else rounding_cell_exact(lm["S"])
    lo,hi = max(Fraction(0), a/unit), min(Fraction(1), b/unit)
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid S")
    cs = r.get("censored")
    if cs is not None and (len(cs)!=len(times) or any(type(x)!=int or x<0 for x in cs)
                           or any(x>y for x,y in zip(cs,cs[1:]))):
        raise ValueError("invalid cumulative censor counts")
    # If events/censoring at t are possible, Y(t+) lies in [Y(next-),Y(t-)].
    rmin = risk[i] if aligned else (risk[i+1] if i+1 < len(times) else 0)
    total = arm.get("events")
    if total is not None and (type(total)!=int or not 0<=total<=n):
        raise ValueError("invalid event total")
    candidates = []
    for y in range(rmin, risk[i]+1):
        # y/(n-C) <= S <= (y+C)/n; permit C=n if y=0.
        cl = max(0, math.ceil(n*lo-y))
        cu = min(n-y, math.floor(n-y/hi)) if hi else (n if y==0 else -1)
        if total is not None:
            cl,cu = max(cl,n-y-total), min(cu,n-total)
        if cs is not None:
            cl,cu = max(cl,cs[i]),min(cu,cs[i])
        if cl<=cu:
            candidates.append((y,cl,cu))
    if not candidates:
        raise ValueError("empty outer set: verify time, cohort, scale, totals and extraction")
    # Complete all unknown statuses with failures (lower) or survivors (upper).
    return dict(n=n, r_min=min(y for y,l,h in candidates), r_max=max(y for y,l,h in candidates),
                c_min=min(l for y,l,h in candidates), c_max=max(h for y,l,h in candidates),
                alive_min=min(y for y,l,h in candidates), alive_max=max(y+h for y,l,h in candidates))


def difference(a,b):
    """First arm minus second arm, finite-cohort event-free proportion."""
    return [a["alive_min"]/a["n"]-b["alive_max"]/b["n"],
            a["alive_max"]/a["n"]-b["alive_min"]/b["n"]]


def contrasts(ep):
    arms = ep.get("arms",[])
    if len(arms)!=2 or not all(a.get("risk_table") for a in arms):
        return []
    by_time = [{l["t"]:l for l in a.get("landmarks",[]) if "S" in l
                and l["t"] in a["risk_table"]["times"]} for a in arms]
    rows = []
    for t in sorted(by_time[0].keys() & by_time[1].keys()):
        for aligned in (False,True):
            row = dict(endpoint=ep["name"], t=t, aligned=aligned, arms=[a["arm"] for a in arms])
            try:
                x,y = [landmark(a,m[t],aligned) for a,m in zip(arms,by_time)]
                row.update(first=x, second=y, diff=difference(x,y))
            except ValueError as err:
                row["skip"] = str(err)
            rows.append(row)
    return rows
