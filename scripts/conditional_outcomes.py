"""Fixed-margin tests. All simulation tails include ties and the observed draw."""
from bisect import bisect_right
from functools import lru_cache
from itertools import accumulate
from math import comb, expm1, log, prod, gcd
from random import Random
import numpy as np

from common import Finding, binom_cdf


def omitted(key, name, message):
    return Finding(key, "info", "not_applicable", name, message)


def allocation(groups, reps, seed, limit=60000):
    """Condition on stratum response totals and overall treated successes.

    Shift each support to start at 0. Reflect all axes if that reduces the
    target. All coefficients, ties and categorical draws use Python integers.
    """
    cells = [(g["a"], g["n1"], g["n0"], g["a"]+g["b"]) for g in groups]
    lower = [max(0,d-m) for x,n,m,d in cells]
    widths = [min(n,d)-lo for (x,n,m,d),lo in zip(cells,lower)]
    s = sum(x for x,n,m,d in cells)-sum(lower)
    reflect = 2*s > sum(widths)
    if reflect:
        s = sum(widths)-s
    if not s or sum(w>0 for w in widths)<2:
        raise ValueError("Conditional support is a singleton.")
    if len(groups)>100 or s>2000 or sum(min(w,s)+1 for w in widths)*(s+1)>2000000:
        raise ValueError("Conditional DP exceeds its size limit.")
    weights = []
    observed = 1
    for (x,n,m,d),lo,width in zip(cells,lower,widths):
        if not width:
            continue
        start = lo+width if reflect else lo
        points = [start-i if reflect else start+i for i in range(min(width,s)+1)]
        # Recurrence avoids computing large combinations at every support point.
        a = points[0]
        v = [comb(n,a)*comb(m,d-a)]
        for a in points[:-1]:
            if reflect:
                v.append(v[-1]*a*(m-d+a)//((n-a+1)*(d-a+1)))
            else:
                v.append(v[-1]*(n-a)*(d-a)//((a+1)*(m-d+a+1)))
        scale = gcd(*v)
        v = [u//scale for u in v]
        observed *= v[abs(x-start)]
        weights.append(v)

    # Suffix coefficients, and number of feasible allocations (not probabilities).
    J = len(weights)
    suffix = [None]*J+[[1]]
    ways = [1]
    for j in reversed(range(J)):
        v, tail = weights[j], suffix[j+1]
        size = min(s+1,len(v)+len(tail)-1)
        z, counts = [0]*size, [0]*size
        for i,w in enumerate(v):
            for t in range(min(size-i,len(tail))):
                z[i+t] += w*tail[t]
                counts[i+t] += ways[t]
        suffix[j], ways = z, counts
    total = suffix[0][s]
    def choices(j,t):
        return range(max(0,t-len(suffix[j+1])+1), min(t+1,len(weights[j])))

    if ways[s] <= limit:
        def enumerate_weights(j,t,w):
            if j == J-1:
                yield w*weights[j][t]
                return
            for i in choices(j,t):
                yield from enumerate_weights(j+1,t-i,w*weights[j][i])
        small = large = 0
        for w in enumerate_weights(0,s,1):
            small += w if w<=observed else 0
            large += w if w>=observed else 0
        return dict(method="exact", allocations=ways[s],
                    heterogeneity=small/total, centrality=large/total)
    if reps<=0:
        raise ValueError("Large conditional support and Monte Carlo disabled.")
    rng = Random(seed)
    @lru_cache(maxsize=1024)
    def cumulative(j,t):
        r = choices(j,t)
        return r.start, list(accumulate(weights[j][i]*suffix[j+1][t-i] for i in r))
    small = large = 1
    for _ in range(reps):
        t,w = s,1
        for j in range(J-1):
            start,cdf = cumulative(j,t)
            i = start+bisect_right(cdf,rng.randrange(cdf[-1]))
            t -= i
            w *= weights[j][i]
        w *= weights[-1][t]
        small += int(w<=observed)
        large += int(w>=observed)
    return dict(method="conditional MC", allocations=ways[s], draws=reps, seed=seed,
                heterogeneity=small/(reps+1), centrality=large/(reps+1))


def rare_binary(row):
    name = row.get("label","Rare binary event")
    key = "B.binary.rare"
    n,x = row.get("n"), row.get("events")
    if (type(n)!=int or type(x)!=int or not 0<=x<=n or n<=0 or
        any(row.get(k) for k in ("clustered","weighted","imputed","paired","informative_followup"))):
        return omitted(key,name,"Need independent, observed binary counts and a positive denominator.")
    details = {}
    message = f"{x}/{n} events."
    if x==0:
        details["risk_at_p01"] = -expm1(log(.01)/n)
        details["risk_at_p05"] = -expm1(log(.05)/n)
        message += f" At p=0.01 the per-person risk threshold is {details['risk_at_p01']:.4%}."
    if row.get("p_min") is None or not row.get("reference"):
        if x:
            return omitted(key,name,"Nonzero counts need a prespecified minimum risk and reference.")
        return Finding("info.binary.zero","info","info",name,message+" Sensitivity only.",
                       source=row.get("source"),details=details)
    risk = float(row["p_min"])
    if not 0<risk<1:
        return omitted(key,name,"p_min must be a probability strictly between 0 and 1.")
    p = binom_cdf(x,n,risk)
    details.update(p_min=risk,reference=row["reference"])
    return Finding(key,"B","flag" if p<.01 else "pass",name,
                   message+f" Lower tail at minimum risk {risk:g} ({row['reference']}).",
                   p_value=p,source=row.get("source"),details=details,
                   assumptions=["Independent Bernoulli outcomes, each risk at least the external minimum."])


def spread_tests(item,arm,totals,s2,maxima,reps,seed):
    """Uniform allocation maximizes lower tails of sum of squares and maximum.
    For rounded totals maximize each p over compatible integers. Never plug
    the largest E into a variance test without checking other E values.
    """
    n = arm["n"]
    tests = []
    if s2 is not None:
        tests.append("variance")
    if maxima:
        tests.append("maximum")
    if not tests:
        return []
    prefix = "B.count_outcome."
    def skip_all(reason):
        return [omitted(prefix+k,item,reason) for k in tests]
    if not totals or min(totals)<0 or n<2 or max(totals)<2:
        return skip_all("Need at least two patients and an informative event total.")
    if reps<=0 or n>1000000 or max(totals)>1000000000 or n*reps*len(totals)>150000000:
        return skip_all("Simulation disabled or budget exceeded for all compatible totals.")
    rng = np.random.default_rng(seed)
    q = np.full(n,1/n)
    best = {k:(-1,None) for k in tests}
    divisor = n-1 if arm.get("sd_divisor")=="n-1" else n
    for e in totals:
        hits = dict.fromkeys(tests,0)
        # Compare n*sum(Y^2) to E^2 + n*divisor*s^2 using an integer cutoff.
        if s2 is not None:
            cutoff = (e*e + n*divisor*s2[1])//n
        batch = max(1,250000//n)
        for j in range(0,reps,batch):
            y = rng.multinomial(e,q,size=min(batch,reps-j))
            if s2 is not None:
                hits["variance"] += int(np.count_nonzero(np.einsum("ij,ij->i",y,y)<=cutoff))
            if maxima:
                hits["maximum"] += int(np.count_nonzero(y.max(axis=1)<=max(maxima)))
        for k in tests:
            best[k] = max(best[k],(hits[k],e))
    out = []
    for k in tests:
        hits,e = best[k]
        p = (hits+1)/(reps+1)
        details = dict(n=n,draws=reps,seed=seed,hits=hits,total_range=[min(totals),max(totals)],
                       maximizing_total=e,method="conditional MC")
        if k=="variance":
            details.update(variance_upper=float(s2[1]),divisor=divisor)
        else:
            details.update(maximum_upper=max(maxima))
        out.append(Finding(prefix+k,"B","flag" if p<.01 else "pass",item,
            f"Small {k}, lower tail {p:.5g} ({hits}/{reps} draws, plus one, E={e}, n={n}).",
            p_value=p,source=arm.get("source"),details=details,
            assumptions=["Independent Poisson counts conditional on fixed intensities, no caps or event-dependent stopping."]))
    return out
