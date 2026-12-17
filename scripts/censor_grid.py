"""Report 2.12-2.17. Censoring counts and censoring intensity from risk tables.

Bounds (4): Y/(n-C) <= S <= (Y+C)/n, evaluated at the rounding cell of every
printed KM value, single visits and adjacent visits. An empty range is a
consistency item (A.censor.count_range): printed KM values and risk counts that
no integer censoring count reconciles, usually a transcription or time-grid
problem. Q_C (reverse-KM increments, parametric bootstrap) is a test: its
bootstrap p is graded like any other test p.
"""
import math
import numpy as np
from common import Finding


def _dec(v):
    t = str(v).strip()
    return len(t.split(".")[1]) if "." in t else 0


def s_cells(arm):
    """Rounding cell of every printed KM value, as proportions, keyed by time."""
    out = {0: (1.0, 1.0)}
    for l in arm.get("landmarks", []):
        if "S" not in l or l.get("estimator", arm.get("estimator", "km")) != "km":
            continue
        scale = 1 if l.get("scale", arm.get("scale")) == "proportion" else 100
        v, h = float(l["S"]), 0.5 * 10 ** -_dec(l["S"])
        out[l["t"]] = (max(v - h, 0) / scale, min(v + h, scale) / scale)
    return out


def counts(arm):
    rt=arm["risk_table"]
    times,ys=rt["times"],rt["at_risk"]
    n=arm.get("n_randomized")
    if arm.get('delayed_entry') or arm.get('time_varying_group'):
        raise ValueError('nonfixed cohort')
    if not n or not times or not ys or times[0]!=0 or ys[0]!=n or len(times)!=len(ys) or any(
            b<=a for a,b in zip(times,times[1:])) or any(b>a or b<0 for a,b in zip(ys,ys[1:])):
        raise ValueError('check risk table')
    d=arm.get('events')
    cs=rt.get("censored")
    if cs is not None and (len(cs)!=len(ys) or any(a>b for a,b in zip(cs,cs[1:]))):
        raise ValueError("check cumulative counts")
    # Risk counts can be immediately before a visit and censor counts inclusive.
    # Do not assume that censoring at baseline is zero in a published table.
    rows=[]
    for i,(t,y) in enumerate(zip(times,ys)):
        lo,hi=(0,n-y) if d is None else (max(0,n-y-d),min(n-d,n-y))
        if cs is not None:
            lo=max(lo,cs[i-1] if i else 0)
            hi=min(hi,cs[i])
        if lo>hi:raise ValueError("inconsistent counts")
        rows.append(dict(time=t,y=y,low=lo,high=hi))
    return rows


def fit(arms,min_risk=10):
    data=[]
    for a in arms:
        rt=a['risk_table']
        ys=dict(zip(rt['times'],rt['at_risk']))
        v={0:(a['n_randomized'],1.)}
        for l in a.get('landmarks',[]):
            t=l['t']
            if t>0 and t in ys and 'S' in l and l.get('estimator',a.get('estimator','km'))=='km':
                s=float(l['S'])/(1 if l.get('scale',a.get('scale'))=='proportion' else 100)
                if s<0 or s>1:raise ValueError("check KM scale")
                if t in v and v[t]!=(ys[t],s):raise ValueError("duplicate KM time")
                v[t]=(ys[t],s)
        data.append(v)
    common=sorted(set(data[0])&set(data[1]))
    times=[t for t in common if all(a[t][0]>=min_risk and a[t][1]>0 for a in data)]
    if len(times)<2:return None
    y,s=np.array([[a[t] for t in times] for a in data]).transpose(2,0,1)
    h=-np.diff(np.log(s))
    c=-np.diff(np.log(y))-h
    if min(c.min(),h.min()) < -1e-10:
        raise ValueError("KM or reverse KM increases, check time/scale")
    return times,y,np.maximum(0,h),np.maximum(0,c),[t for t in common if t not in times]


def statistic(y,c):
    variance=(-np.expm1(-c)/np.maximum(y[:,1:],1)).sum(axis=0)
    return np.sum((c[0]-c[1])**2/np.maximum(1e-16,variance))


def test(y,h,c,B=19999,seed=43711):
    # Common censoring hazard per interval estimated using person-time weights.
    # Fit failure hazards separately. All hazards constant within each interval.
    rng=np.random.default_rng(seed)
    expo=np.divide(y[:,:-1]-y[:,1:],h+c,out=y[:,:-1].astype(float),where=(h+c)>0)
    null=(expo*c).sum(axis=0)/expo.sum(axis=0)
    obs=statistic(y,c)
    def simulate(n,f,r):
        survive=np.full(B,int(n))
        hazards=[]; variances=[]; alive=np.ones(B,dtype=bool)
        for a,b in zip(f,r):
            m=rng.binomial(survive,-math.expm1(-a-b))
            ranks=np.arange(int(m.max()))[None,:]
            at=survive[:,None]-ranks
            drop=(ranks<m[:,None]) & (rng.random(at.shape)<b/max(1e-16,a+b))
            H=np.where(drop,np.log1p(1/np.maximum(1,at-1)),0.).sum(1)
            survive-=m
            alive&=survive>0
            hazards.append(H)
            variances.append(-np.expm1(-H)/np.maximum(survive,1))
        return np.array(hazards),np.array(variances),alive
    a,v,ok=simulate(y[0,0],h[0],null)
    b,w,ok2=simulate(y[1,0],h[1],null)
    q=np.sum((a-b)**2/np.maximum(1e-16,v+w),axis=0)
    valid=ok&ok2
    return obs,(1+(q[valid]>=obs).sum())/(1+valid.sum()),1-valid.mean(),null

def censor_test(arms,reps,seed):
    tables=[counts(a) for a in arms]
    direct=all(a["risk_table"].get("censored") is not None for a in arms)
    has_events=all(a.get("events") is not None for a in arms)
    out=dict(cumulative=direct,events=has_events)
    details=dict(bounds=tables)
    if direct:
        out.update(status='reported_counts',censors=[a["risk_table"]["censored"] for a in arms])
        return out,details
    if any(a['risk_table'].get('times_note') for a in arms):
        return dict(out,status='verify_grid'),details
    try:
        fitted=fit(arms)
    except ValueError as exc:
        return dict(out,status='review',reason=str(exc)),details
    if fitted is None:
        return dict(out,status='bounds_only' if has_events else 'insufficient'),details
    times,y,h,c,removed=fitted
    out.update(times=times[1:],sparse_omitted=removed)
    # Cumulative counts using adjacent landmark KM ratios plus counts at intervening visits.
    for i,(table,arm) in enumerate(zip(tables,arms)):
        by_t={x['time']:x for x in table}
        cells=s_cells(arm)
        n=arm['n_randomized']
        lo=hi=0
        for j,t in enumerate(times[1:]):
            prev=times[j]
            Y0,Y=float(y[i,j]),float(y[i,j+1])
            S_lo,S_hi=cells[t]
            P_lo,P_hi=cells[prev]
            # single visit, report (4), at the rounding cell of S
            one_lo=math.ceil(n*S_lo-Y-1e-9)
            one_hi=math.floor(n-Y/S_hi+1e-9) if S_hi>0 else n
            # adjacent visits: ratio of the two survival cells
            r_lo,r_hi=S_lo/P_hi,min(S_hi/P_lo,1.0)
            lo=max(by_t[t]['low'],one_lo,lo+math.ceil(Y0*r_lo-Y-1e-9))
            hi=min(by_t[t]['high'],one_hi,hi+math.floor(Y0-Y/r_hi+1e-9) if r_hi>0 else n)
            by_t[t].update(reverse_km=math.exp(-sum(c[i,:j+1])),adjacent_lo=lo,adjacent_hi=hi)
            if lo>hi:
                out['count_review']=True
                out.setdefault('empty',[]).append(dict(arm=arm.get('arm',i),time=t,low=lo,high=hi))
    if out.get('count_review'):
        return dict(out,status='review',reason='no integer count under aligned printed KM values'),details
    if c.sum()<1e-10:return dict(out,status='no_censor_signal'),details
    if not reps:return dict(out,status='km_only'),details
    q,p,excluded,null=test(y,h,c,B=reps,seed=seed)
    details.update(increments=c.tolist(),pooled=null.tolist())
    out.update(Q=float(q),excluded=float(excluded),reps=reps)
    if excluded>.01:return dict(out,status="sparse_simulation"),details
    return dict(out,status="reverse_km",p_boot=float(p)),details


def findings(ep, reps, seed):
    arms = ep.get("arms", [])
    name = ep.get("name", "?")
    if len(arms) != 2 or not all(a.get("risk_table") for a in arms) or any(
            a.get("time_varying_group") or a.get("delayed_entry") for a in arms):
        return []
    try:
        v, _ = censor_test(arms, reps, seed)
    except (ValueError, KeyError, TypeError, IndexError) as err:
        return [Finding("C.censor.reverse_km", "info", "not_applicable", name, f"Not computed: {err}.")]
    out = []
    if v.get("count_review"):
        where = "; ".join(f"{e['arm']} at t={e['time']}: [{e['low']}, {e['high']}]" for e in v.get("empty", []))
        out.append(Finding("A.censor.count_range", "A", "fail", name,
                           "No integer number of censored patients reproduces the printed risk counts and "
                           f"KM values at their rounding cells ({where}).",
                           alternative_explanations=["risk counts and KM read from different time points",
                                                     "events at the landmark itself", "transcription error"]))
    elif v.get("status") in ("reverse_km","km_only","no_censor_signal","sparse_simulation"):
        out.append(Finding("A.censor.count_range","A","pass",name,"Aligned KM cells admit integer censor counts."))
    else:
        out.append(Finding("A.censor.count_range","info","not_applicable",name,
                           v.get("reason") or f"KM count reconstruction unavailable ({v.get('status')})."))
    if v.get("status") == "reverse_km":
        out.append(Finding("C.censor.reverse_km", "C", "flag" if v["p_boot"] < 0.05 else "pass", name,
                           f"Censoring increments differ between arms: Q_C = {v['Q']:.3f}, bootstrap upper "
                           f"tail {v['p_boot']:.3g} over {len(v['times'])} intervals.",
                           p_value=v["p_boot"], details={"times": v["times"]},
                           alternative_explanations=["different follow-up schedules or assessment rules"]))
    elif v.get("status") not in ("review",):
        out.append(Finding("C.censor.reverse_km", "info", "not_applicable", name,
                           f"Q_C not computed ({v.get('status')})."))
    return out
