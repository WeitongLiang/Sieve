"""Report 2.7-2.11. Unusually similar subgroup HRs within one baseline partition.

Q = sum w_i (h_i - h_w)^2 over the disjoint subgroups of one characteristic;
under a common effect Q ~ chi2(K-1) and the lower tail is largest there
(noncentral chi2 is stochastically increasing). Rounding: Q is nondecreasing in
every weight, so the largest Q compatible with the printed digits uses each
row's smallest SE and a vertex of the HR rounding box; the reported p is the
lower tail at that Q (the largest p, conservative). Rows whose interval is not
log-symmetric within rounding are dropped (equation (1) does not apply).

B.forest.similarity   test (graded)
A.forest.event_sum    consistency: subgroup events do not add to the overall
                      count when the subgroups cover the cohort
"""
import itertools
import math
from collections import defaultdict
from common import chi2_cdf, Finding
from cox_gap import reported_fit, confidence, _decimals
from hr_checks import log_wald_ok
from statistics import NormalDist


def local(rows):
    fits=[reported_fit(x) for x in rows]
    w=[1/s**2 for _,s in fits]
    center=sum(v*h for v,(h,_) in zip(w,fits))/sum(w)
    q=sum(v*(h-center)**2 for v,(h,_) in zip(w,fits))
    return q,chi2_cdf(q,len(rows)-1)


def _q(h, w):
    c = sum(a*b for a, b in zip(w, h))/sum(w)
    return sum(a*(b-c)**2 for a, b in zip(w, h))


def local_rounded(rows, exact_limit=12):
    """Largest Q (and its lower-tail p) over the rounding cells of all rows."""
    boxes, w = [], []
    for x in rows:
        z = NormalDist().inv_cdf(.5+confidence(x)/2)
        hr, lo, hi = (float(x[k]) for k in ("hr", "lo", "hi"))
        dh, dl, du = (0.5*10**-_decimals(x[k]) for k in ("hr", "lo", "hi"))
        boxes.append((math.log(max(hr-dh, 1e-300)), math.log(hr+dh)))
        s_min = (math.log(max(hi-du, 1e-300)) - math.log(lo+dl))/(2*z)
        if s_min <= 0:
            raise ValueError("interval too narrow for its rounding")
        w.append(1/s_min**2)
    if len(rows) <= exact_limit:
        q = max(_q(v, w) for v in itertools.product(*boxes))
    else:
        mids = [(a+b)/2 for a, b in boxes]
        c = sum(a*b for a, b in zip(w, mids))/sum(w)
        q = sum(a*(abs(m-c)+(b[1]-b[0])/2)**2 for a, m, b in zip(w, mids, boxes))
    return q, chi2_cdf(q, len(rows)-1)


def totals(r):
    def count(key,left,right):
        if r.get(key) is not None:return r[key]
        if None not in (r.get(left),r.get(right)):return r[left]+r[right]
    return count("n_total","n_arm1","n_arm0"),count("events_total","events_arm1","events_arm0")


def forest(ep):
    sets=defaultdict(list)
    overall=[]
    for r in ep.get("hr_rows",[]):
        name=r.get('partition')
        if name and name.lower()!='overall':sets[name].append(r)
        elif name or 'overall' in r.get('label','').lower():overall.append(r)
    n,d=totals(overall[0]) if len(overall)==1 else (None,None)
    out=[]
    for key,rows in sets.items():
        kept=[x for x in rows if log_wald_ok(x)]
        r=dict(partition=key,k=len(rows))
        if len(kept)<len(rows):
            r['asymmetric_dropped']=[x.get('subgroup') or x.get('label') for x in rows if x not in kept]
        if 'response' in key.lower() or any(x.get('postbaseline') for x in rows):
            r['skip']='postbaseline'
            out.append(r)
            continue
        if len(kept)<2:
            r['skip']='fewer than two log-Wald rows' if len(rows)>=2 else 'single'
            out.append(r)
            continue
        out.append(r)
        if 'response' in key.lower() or any(x.get('postbaseline') for x in rows):
            r['skip']='postbaseline'
            continue
        if len(rows)<2:
            r['skip']='single'
            continue
        if any(x.get('overlapping') or x.get('shared_fit') for x in rows):
            r['skip']='dependent estimates'
            continue
        sizes,events=zip(*(totals(x) for x in rows))
        if n is not None and None not in sizes:
            r.update(n_sum=sum(sizes),n_overall=n)
            if sum(sizes)>n:
                r['skip']='check overlapping groups'
                continue
            if sum(sizes)==n and d is not None and None not in events:
                r.update(events_sum=sum(events),events_overall=d,count_mismatch=sum(events)!=d)
        try:
            q,p=local(kept)
            r['Q']=q
            if q<1e-14:
                r['printed_match']=True
            r['p_marginal']=p
            qr,pr=local_rounded(kept)
            r.update(Q_rounding=qr,p_rounding=pr)
        except (ValueError,KeyError,TypeError):
            r['skip']='unavailable estimate'
    return out,dict(partitions=len(out),tested=sum('p_marginal' in r for r in out),
                    count_mismatches=sum(bool(r.get('count_mismatch')) for r in out),
                    matches=sum(bool(r.get('printed_match')) for r in out),
                    status='local' if any('p_marginal' in r for r in out) else 'review')


def findings(ep):
    """Graded findings for one endpoint."""
    parts, _ = forest(ep)
    out = []
    name = ep.get("name", "?")
    for r in parts:
        item = f"{name} / {r['partition']}"
        if "count_mismatch" not in r:
            out.append(Finding("A.forest.event_sum","info","not_applicable",item,
                               "Need complete subgroup and overall counts for the same population."))
        elif not r["count_mismatch"]:
            out.append(Finding("A.forest.event_sum","A","pass",item,"Subgroup events sum to overall."))
        elif r["count_mismatch"]:
            out.append(Finding("A.forest.event_sum", "A", "fail", item,
                               f"Subgroups cover the {r['n_overall']} patients but their events add to "
                               f"{r['events_sum']}, not {r['events_overall']}."))
        if "p_rounding" in r:
            extra = " Printed HRs identical." if r.get("printed_match") else ""
            out.append(Finding("B.forest.similarity", "B", "flag" if r["p_rounding"] < 1e-3 else "pass", item,
                               f"Q = {r['Q']:.4g} on {r['k'] - len(r.get('asymmetric_dropped', [])) - 1} df; "
                               f"lower tail {r['p_marginal']:.4g} at the printed digits, "
                               f"{r['p_rounding']:.4g} at the least favourable rounding.{extra}",
                               p_value=r["p_rounding"],
                               details={k: r[k] for k in ("Q", "Q_rounding", "p_marginal", "asymmetric_dropped") if k in r},
                               assumptions=["disjoint baseline subgroups, independent normal log HRs, fixed SEs"]))
        elif r.get("skip"):
            out.append(Finding("B.forest.similarity", "info", "not_applicable", item, r["skip"]))
    return out
