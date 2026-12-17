"""Conditional screens based on published margins. No simulated patient records."""
from math import comb, isqrt, lcm, log, sqrt
from functools import lru_cache
from statistics import NormalDist
from common import Finding
from conditional_outcomes import allocation


def skip(item, why, key):
    return Finding(key, "info", "not_applicable", item, why)


def baseline_balance(levels, ns, name, budget=150000):
    """Exact central Pearson tail at fixed margins. Prune by Cauchy-Schwarz."""
    key = "B.t1.balance"
    if len(ns) != 2 or min(ns) <= 0 or any(len(c) != 2 or min(c) < 0 for c in levels):
        return skip(name, "Requires two arms and nonnegative cells.", key)
    if [sum(c[j] for c in levels) for j in (0, 1)] != list(ns):
        return skip(name, "Incomplete or overlapping categories.", key)
    cells = sorted((sum(c), c[0]) for c in levels if sum(c))
    if len(cells) < 2 or len(cells) > 64:
        return skip(name, "Need a nondegenerate categorical table of manageable size.", key)
    # Q is increasing in sum(x_j^2/m_j). Compare integer scores, including ties.
    scale = lcm(*(m for m, x in cells))
    cutoff = sum(x*x*(scale//m) for m, x in cells)
    n, total = ns[0], sum(ns)
    C = lru_cache(maxsize=4096)(comb)
    def visit(i, draws, remaining, slack):
        nonlocal budget
        m = cells[i][0]
        if i == len(cells)-1:
            return C(m, draws) if draws*draws*scale <= slack*m else 0
        rest = remaining-m
        mass = 0
        # Solve x²/m + (draws-x)²/rest <= slack/scale before enumerating.
        radius = isqrt(max(0, m*rest*(remaining*slack-scale*draws**2)//scale))
        start = max(0, draws-rest, (m*draws-radius+remaining-1)//remaining)
        end = min(m, draws, (m*draws+radius)//remaining)
        for x in range(start, end+1):
            budget -= 1
            if budget < 0:
                raise OverflowError
            rem = slack - x*x*(scale//m)
            if rem*rest >= (draws-x)**2*scale:
                mass += C(m, x)*visit(i+1, draws-x, rest, rem)
        return mass
    try:
        p = visit(0, n, total, cutoff)/comb(total, n)
    except OverflowError:
        return skip(name, "Exact enumeration limit reached.", key)
    q = (total*total*cutoff/scale - total*n*n)/(n*(total-n))
    return Finding(key, "B", "flag" if p < .001 else "pass", name,
                   f"Fixed-margin balance: Q={q:.5g}, lower tail={p:.5g}.",
                   p_value=p, details={"Q":q,"levels":len(cells)},
                   assumptions=["Complete two-arm randomization conditional on sizes, mutually exclusive levels."])


def binary_precision(row):
    """Report 3.1. Lower bound on the log-OR SE of a logistic fit from the 4 cells.

    The bound stays valid when the fitted sample is a subset of the counted
    patients (each 1/cell term only grows), not when it is a superset
    (imputation). The printed interval is read at its widest compatible
    limits, so rounding can only weaken a violation."""
    name = row.get("label", "Binary outcome")
    key = "A.logistic.precision"
    a, b, n, m = (row.get(k) for k in ("a","b","n1","n0"))
    total = row.get("n_total")
    if any(v is not None and (type(v)!=int or v<=0) for v in (n,m,total,a,b)):
        return skip(name,"Invalid sizes or zero cells.",key)
    if row.get("binary_predictor") is False or row.get("continuous") or row.get("ordinal"):
        return skip(name,"Only for a unit-coded binary exposure.",key)
    if n and m:
        if (total and n+m!=total) or (a and a>=n) or (b and b>=m):
            return skip(name,"Inconsistent denominators or zero cells.",key)
        floor = sqrt((1/a+1/(n-a) if a else 4/n)+(1/b+1/(m-b) if b else 4/m))
        bound = "four cells" if a and b else ("partial cells" if a or b else "arm sizes")
    elif total and n is None and m is None and a is None and b is None:
        floor, bound = 4/sqrt(total), "total N"
    else:
        return skip(name,"Need both arm sizes or total N.",key)
    if bound!="four cells" and (row.get("model") not in ("logistic","logit") or
                                row.get("binary_predictor") is not True):
        return skip(name,"Reduced margins need confirmed 0/1 exposure and stated logistic model.",key)
    if (row.get("model","logistic") not in ("logistic","logit","unknown",None)
        or row.get("variance","model") not in ("model","unknown",None)
        or row.get("ci_method","wald") not in ("wald","unknown",None)
        or any(row.get(k) for k in ("penalized","weighted","interaction","clustered",
                                     "imputed","stratified","different_sample","robust","matched"))):
        return skip(name,"Ordinary logistic information bound does not apply.",key)
    if row.get("model") in ("unknown",None) and row.get("adjusted"):
        # an adjusted OR from an unstated model could be Mantel-Haenszel or GEE
        return skip(name,"Adjusted odds ratio without a stated logistic model.",key)
    try:
        L,U = float(row["lo"]),float(row["hi"])
        hL = 0.5*10**-decimals(row["lo"]); hU = 0.5*10**-decimals(row["hi"])
        level = float(row.get("level",95))
        z = NormalDist().inv_cdf(.5+.5*(level/100 if level>1 else level))
        if not (0<L<U< float("inf") and z>0):
            raise ValueError
    except (ValueError,TypeError,KeyError):
        return skip(name,"Need positive log-Wald limits and a valid confidence level.",key)

    se = log(U/L)/(2*z)
    se_wide = log((U+hU)/max(L-hL,1e-300))/(2*z) if L-hL > 0 else float("inf")
    ratio = (floor/se_wide)**2          # implied information / maximum information
    violated = se_wide < floor*(1-1e-10)
    return Finding(key,"A","fail" if violated else "pass",name,
                   f"Published log OR SE {se:.5g} (widest reading {se_wide:.5g}); "
                   f"logistic lower bound ({bound}) {floor:.5g}; information ratio {ratio:.3g}.",
                   severity=("strong" if ratio >= 1.25 else "weak") if violated else None,
                   premise="stated",
                   details={"bound":bound,"se":se,"se_widest":se_wide,"minimum_se":floor,"information_ratio":ratio},
                   assumptions=["Unweighted logistic MLE with intercept and treatment main effect, "
                                "unit-coded binary exposure in the counted sample or a subset, model-based Wald CI."],
                   alternative_explanations=["robust, penalized or imputed analysis",
                                             "cells from a different population than the model"],
                   source=row.get("source"))


def decimals(text):
    t = str(text).strip()
    return len(t.split(".")[1]) if "." in t else 0


def binary_partition(row, reps=9999, seed=736890):
    """Two or more disjoint baseline strata. Condition on both response totals and treated successes."""
    name = row.get("label","Binary strata")
    key = "B.binary.conditional"
    groups = row.get("strata",[])
    if (len(groups)<2 or any(row.get(k) for k in ("overlap","overlapping","postbaseline",
            "clustered","imputed","weighted","paired"))):
        return skip(name,"Requires at least two disjoint independent baseline strata.",key)
    records = []
    for g in groups:
        a,b,n,m = (g.get(k) for k in ("a","b","n1","n0"))
        if any(type(v)!=int for v in (a,b,n,m)) or not (0<=a<=n and 0<=b<=m and min(n,m)>0):
            return skip(name,"Invalid stratum counts.",key)
        records.append((a,n,m,a+b))
    if len(groups)>2:
        try:
            result = allocation(groups,reps,seed)
        except ValueError as exc:
            return skip(name,str(exc),key)
        left,right = result["heterogeneity"],result["centrality"]
        p = min(1.,2*min(left,right))
        return Finding(key,"B","flag" if p<.001 else "pass",name,
            f"{len(groups)} strata ({result['method']}), heterogeneity {left:.5g}, centrality {right:.5g}.",
            p_value=p,details=result,source=row.get("source"),
            assumptions=["Independent binomials in disjoint baseline strata with common odds ratio."])
    (x,n,m,d),(y,u,v,e) = records
    s = x+y
    low = max(0,d-m,s-min(e,u))
    high = min(n,d,s-max(0,e-v))
    if high<=low or high-low>50000:
        return skip(name,"Conditional support is a singleton or exceeds the enumeration limit.",key)
    # Adjacent integer weights permit exact probability ordering even with zero cells.
    w = comb(n,low)*comb(m,d-low)*comb(u,s-low)*comb(v,e-s+low)
    weights=[w]
    for i in range(low,high):
        j=s-i
        w=w*(n-i)*(d-i)*j*(v-e+j)//((i+1)*(m-d+i+1)*(u-j+1)*(e-j+1))
        weights.append(w)
    obs=weights[x-low]
    whole=sum(weights)
    ordinary=sum(w for w in weights if w<=obs)/whole
    central=sum(w for w in weights if w>=obs)/whole
    # Zelen heterogeneity tail and the reverse (unusually central) tail.
    p=min(1.,2*min(central,ordinary))
    return Finding(key,"B","flag" if p<.001 else "pass",name,
                   f"Conditional allocation: heterogeneity {ordinary:.5g}, centrality {central:.5g}.",
                   p_value=p,details={"heterogeneity":ordinary,"centrality":central,
                       "support":[low,high],"observed":x,"mode_mass":max(weights)/whole},
                   assumptions=["Independent binomials, common odds ratio across two disjoint strata."],
                   source=row.get("source"))


def occupancy(n,E,K):
    """P(at least K distinct recipients of E independent uniform draws).
    State K absorbs all larger counts. This avoids subtraction from one."""
    if not (0<=K<=min(n,E) and n>0 and (K>0 or E==0)):
        raise ValueError("Inconsistent occupancy margins")
    if K<=1:
        return 1.
    if E*K>12000000:
        raise OverflowError("Occupancy table too large")
    prob=[1.]+[0.]*K
    for t in range(E):
        prob[K]+=prob[K-1]*((n-K+1)/n)
        for k in range(min(K-1,t+1),0,-1):
            prob[k]=(prob[k]*k+prob[k-1]*(n-k+1))/n
        prob[0]=0.
    return min(1.,prob[K])


def count_spread(name,arm,totals,affected):
    key="B.count_outcome.occupancy"
    item=name+" / "+arm.get("arm","?")
    n=int(arm["n"])
    if (not totals or not affected or n<2 or
            any(arm.get(k) for k in ("capped","first_event","binary","adjusted","informative_followup"))):
        return skip(item,"Need raw repeatable events and number affected in the same cohort.",key)
    E,K=max(totals),min(affected)
    if E<=1 or K<=1 or K>min(E,n):
        return skip(item,"No informative compatible occupancy contrast.",key)
    try:
        p=occupancy(n,E,K)
    except OverflowError as exc:
        return skip(item,str(exc),key)
    return Finding(key,"B","flag" if p<.01 else "pass",item,
                   f"{K} affected by {E} events among {n} patients, upper tail {p:.5g}.",
                   p_value=p,details={"n":n,"events":E,"affected":K,
                    "mean_uniform":n*(1-(1-1/n)**E)},
                   assumptions=["Independent Poisson counts conditional on fixed intensities. No cap or event-dependent stopping."],
                   source=arm.get("source"))
