"""Report 2.1-2.6. Cox information bound and the two-scenario censoring simulation.

Bound. A log-Wald interval implies information I = 1/s^2 with s = log(U/L)/(2z).
For a Cox partial likelihood (Breslow or Efron ties, stratified or with
covariates) I <= D1 D0 / D; for any log-rank/Peto or Cox interval I <= D/4.
The sharper bound is used only when the row states a Cox model
("hr_model": "cox"); otherwise D/4. The interval is read at its widest
compatible limits, so rounding never creates a violation. Using counts from a
superset of the analysed patients keeps the bound valid (it increases in each
count); counts from a subset or imputed data do not.

Grading: A.cox.information is a constraint, strong when the widest-reading
information is >= 1.25 x the bound. C.cox.simulation is a test: its p value
is the larger of the two scenario tails (the interval must look too narrow
under both censoring scenarios), graded like any other test p.
"""
import math
from statistics import NormalDist
import numpy as np

def rates(n,d,h,model):
    # Fit common baseline from pooled events, using reported HR as plug-in.
    def prob(x):
        return -math.expm1(-x) if model=='end' else x/(1+x)
    lo,hi=0.,1.
    if d>=sum(n) or not 0<h<math.inf:
        raise ValueError("need censoring and positive hazard ratio")
    while n[0]*prob(hi*h)+n[1]*prob(hi)<d:
        hi*=2
        if hi>1e20:raise ValueError("extreme HR")
    for _ in range(55):
        x=(lo+hi)/2
        if n[0]*prob(x*h)+n[1]*prob(x)<d:lo=x
        else:hi=x
    return np.clip([prob(x*h),prob(x)],1e-14,1-1e-14)

def draw(n,d,rng,B,model,p):
    # With d fixed, draw d event times and n-d censoring times conditional on type.
    if model=='end':
        # failure times exponential truncated at administrative cutoff 1
        fail=np.log1p(-p*rng.random((B,d)))/np.log1p(-p)
        return fail,np.ones((B,n-d))
    # Exponential T and C with independent C of rate 1 in both arms.
    # Exit time is independent of type within arm. T rate = p/(1-p).
    time=rng.exponential(1-p,(B,n))
    return time[:,:d],time[:,d:]

def risks(n1,n0,d1,d0,rng,B,mode,ps):
    t1,c1=draw(n1,d1,rng,B,mode,ps[0])
    t0,c0=draw(n0,d0,rng,B,mode,ps[1])
    order=np.argsort(np.hstack([t1,t0,c1,c0]),axis=1)
    event=order<d1+d0
    arm1=(order<d1)|((order>=d1+d0)&(order<d1+d0+n1-d1))
    a=n1-arm1.cumsum(axis=1)+arm1
    b=n1+n0-np.arange(n1+n0)-a
    return a[event].reshape(B,-1),b[event].reshape(B,-1)

def refit(a,b,d1):
    # unique binary Cox root. Separation gives nonfinite coefficient.
    valid=((a>0).sum(1)>d1)&((b==0).sum(1)<d1)
    left=np.full(len(a),-30.);right=-left
    for j in range(30):
        h=np.exp((left+right)*.5)[:,None];q=a*h/(a*h+b)
        small=q.sum(1)<d1
        left=np.where(small,(left+right)*.5,left)
        right=np.where(small,right,(left+right)*.5)
    beta=(left+right)*.5
    h=np.exp(beta)[:,None];q=a*h/(a*h+b)
    return beta,(q*(1-q)).sum(1),valid


def simulate_widths(n,d,h,model,z,places,rng,reps):
    ps=rates(n,sum(d),h,model)
    widths=[]
    batch=max(1,min(500,250000//sum(n)))
    for i in range(0,reps,batch):
        a,b=risks(*n,*d,rng,min(batch,reps-i),model,ps)
        beta,info,valid=refit(a,b,d[0])
        q=z/np.sqrt(np.maximum(info,1e-6))
        with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
            lo=np.round(np.exp(beta-q),places[0])
            hi=np.round(np.exp(beta+q),places[1])
            widths.append(np.where(valid & (lo>0),hi/lo,np.inf))
    return np.concatenate(widths)


def mc(n,d,h,width,z,places,rng,reps):
    out={}
    for mode in ('end','drop'):
        sim=simulate_widths(n,d,h,mode,z,places,rng,reps)
        out['tail_'+mode]=(1+int(np.sum(sim<=width+1e-12)))/(reps+1)
        out['nonfinite_'+mode]=float(np.mean(~np.isfinite(sim)))
    out['both_small']=max(out['tail_end'],out['tail_drop'])<=.05
    return out


def fill_sizes(row,ep):
    """Link only one verified overall comparison, never borrow sizes for a subgroup."""
    arms=ep.get('arms',[])
    if (len(arms)!=2 or str(row.get('partition','')).lower()!='overall'
            or any(row.get(k)!=None for k in ('n_arm1','n_arm0'))):
        return row
    counts=[a.get('events') for a in arms]
    n=[a.get('n_randomized') for a in arms]
    if (all(type(k)==int for k in n+counts) and sum(n)==row.get('n_total')
            and counts==[row.get('events_arm1'),row.get('events_arm0')]
            and (counts[0]!=counts[1] or n[0]==n[1])):
        return dict(row,n_arm1=n[0],n_arm0=n[1],linked=True)
    return row


def confidence(row):
    level=float(row.get('level',95)) if row.get('level_stated',True) else 95.
    return level/100 if level>1 else level


def reported_fit(row):
    """Log HR and log-scale standard error directly from the reported interval."""
    if row.get("ci_method") not in (None, "unknown", "wald"):
        raise ValueError("not a Wald interval")
    level = float(row.get("level",95)) if row.get("level_stated",True) else 95.
    if level>1:
        level/=100
    hr,lo,hi=(float(row[k]) for k in ("hr","lo","hi"))
    if not (0<level<1 and 0<lo<=hr<=hi<math.inf and lo<hi):
        raise ValueError("check HR, limits or level")
    se=(math.log(hi)-math.log(lo))/(2*NormalDist().inv_cdf((1+level)/2))
    return math.log(hr),se


def _decimals(v):
    t = str(v).strip()
    return len(t.split(".")[1]) if "." in t else 0


def widest_se(row, z):
    """log-scale SE of the widest interval compatible with the printed limits."""
    L, U = float(row["lo"]), float(row["hi"])
    L -= 0.5 * 10 ** -_decimals(row["lo"])
    U += 0.5 * 10 ** -_decimals(row["hi"])
    if L <= 0:
        return math.inf
    return (math.log(U) - math.log(L)) / (2 * z)


def direct_information(row, rng, reps):
    """Screen on the reported scale. Returns a status dict (research API)."""
    from hr_checks import log_wald_ok
    try:
        beta,se=reported_fit(row)
    except (ValueError,TypeError,KeyError) as exc:
        return dict(status="check_input",reason=str(exc))
    if not log_wald_ok(row):
        return one_sided(row)
    out=dict(log_hr=beta,se=se)
    if (row.get("weighted") or row.get("penalized") or row.get("variance")=="robust"
            or row.get("ties")=="exact"):
        return dict(out,status="se_only")
    a,b=row.get("events_arm1"),row.get("events_arm0")
    split=None not in (a,b)
    d=row.get("events_total",a+b if split else None)
    if d is None:
        return dict(out,status="need_events")
    if type(d)!=int or d<=0 or (split and
            (type(a)!=int or type(b)!=int or min(a,b)<=0 or a+b!=d)):
        return dict(out,status="check_counts")
    cox=(row.get("hr_model") or row.get("model") or "").lower() in ("cox","cox_ph","coxph")
    cap=a*b/d if (split and cox) else d/4
    z=NormalDist().inv_cdf(.5+confidence(row)/2)
    info=1/se**2
    info_wide=1/widest_se(row,z)**2
    out.update(above_cap=info_wide>cap*(1+1e-9),info=info,info_widest=info_wide,cap=cap,
               bound="D1*D0/D" if (split and cox) else "D/4",
               info_ratio=info_wide/cap,gap=cap-info_wide)
    if not split:
        return dict(out,status="total_only")
    if row.get("covariates") or row.get("stratified"):
        return dict(out,status="adjusted_or_stratified")
    if "response" in str(row.get("partition","")).lower():
        return dict(out,status="postbaseline_group")
    n=(row.get('n_arm1'),row.get('n_arm0'))
    if None in n:return dict(out,status='need_arm_sizes')
    if not all(type(i)==int for i in n) or a>n[0] or b>n[1] or row.get("n_total",sum(n))!=sum(n):
        return dict(out,status='check_counts')
    if a+b==sum(n):return dict(out,status='complete_bound_only')
    if row.get('delayed_entry') or row.get('has_ties') or row.get("ties")=="breslow":
        return dict(out,status='bound_only')
    if not reps:return dict(out,status='mc_disabled')
    places=tuple(_decimals(row[k]) for k in ('lo','hi'))
    tails=mc(n,(a,b),float(row['hr']),float(row['hi'])/float(row['lo']),z,places,rng,reps)
    return dict(out,status='censored_mc',reps=reps,**tails)


def one_sided(row):
    """Interval not log-symmetric (profile likelihood, or unknown). Each event
    contributes at most 1/4 to -l''(b) at every b, so a Wald or likelihood-ratio
    limit lies at least z / sqrt(D/4) from the estimate on the log scale. The
    nearer side, read at its widest, gives I_side = (z / side)^2 <= D/4."""
    method=(row.get("ci_method") or "unknown").lower()
    if method not in ("unknown","wald","lr","profile","likelihood"):
        return dict(status="other_interval",reason=f"{method} interval")
    if (row.get("weighted") or row.get("penalized") or row.get("variance")=="robust"):
        return dict(status="se_only")
    a,b=row.get("events_arm1"),row.get("events_arm0")
    d=row.get("events_total",a+b if None not in (a,b) else None)
    if type(d)!=int or d<=0:
        return dict(status="need_events")
    hr,lo,hi=(float(row[k]) for k in ("hr","lo","hi"))
    hh=0.5*10**-_decimals(row["hr"])
    lo_w=lo-0.5*10**-_decimals(row["lo"]); hi_w=hi+0.5*10**-_decimals(row["hi"])
    if lo_w<=0 or hr-hh<=0:
        return dict(status="check_input",reason="limits too small for their rounding")
    side=min(math.log(hi_w/(hr-hh)),math.log((hr+hh)/lo_w))
    if side<=0:
        return dict(status="check_input",reason="estimate outside interval")
    z=NormalDist().inv_cdf(.5+confidence(row)/2)
    info_side=(z/side)**2
    cap=d/4
    return dict(status="one_sided",above_cap=info_side>cap*(1+1e-9),info=info_side,info_widest=info_side,
                cap=cap,bound="D/4 (nearer side)",info_ratio=info_side/cap,gap=cap-info_side)


def findings(row, ep, rng, reps):
    """Report 2.2-2.4 as graded findings."""
    from common import Finding
    r = fill_sizes(row, ep)
    label, src = r.get("label", "?"), r.get("source")
    res = direct_information(r, rng, reps)
    if "cap" not in res:
        return [Finding("A.cox.information", "info", "not_applicable", label,
                        "Information bound not applied: " + res.get("status", "?")
                        + (f" ({res['reason']})" if res.get("reason") else "") + ".")]
    out = []
    ratio = res["info_ratio"]
    if res["above_cap"]:
        out.append(Finding("A.cox.information", "A", "fail", label,
              f"Interval implies information {res['info_widest']:.2f} even at its widest reading "
              f"(printed {res['info']:.2f}), above the bound {res['bound']} = {res['cap']:.2f} "
              f"from the event counts (ratio {ratio:.3g}).",
              severity="strong" if ratio >= 1.25 else "weak",
              premise="stated" if res["bound"] == "D1*D0/D" else "none", source=src,
              details={k: res[k] for k in ("info", "info_widest", "cap", "bound", "info_ratio")},
              assumptions=["log-Wald interval with model-based variance",
                           "event counts from (a superset of) the analysed patients",
                           "Cox partial likelihood" if res["bound"] == "D1*D0/D" else "Cox or log-rank based HR"],
              alternative_explanations=["interval and events from different analyses or data cuts",
                                        "robust or bootstrap variance", "transcription error"]))
    else:
        out.append(Finding("A.cox.information", "A", "pass", label,
              f"Information {res['info_widest']:.2f} (widest reading) within the bound "
              f"{res['bound']} = {res['cap']:.2f} (ratio {ratio:.3g}).", source=src,
              details={k: res[k] for k in ("info", "info_widest", "cap", "bound", "info_ratio")}))
    if res.get("status") == "censored_mc":
        msg = (f"Two censoring scenarios, {res['reps']} simulations each: tail frequencies "
               f"{res['tail_end']:.3g} (administrative) and {res['tail_drop']:.3g} (random).")
        out.append(Finding("C.cox.simulation", "C", "flag" if res["both_small"] else "pass", label,
                           msg + (" Both <= 0.05." if res["both_small"] else ""),
                           p_value=max(res["tail_end"], res["tail_drop"]), source=src,
                           details={k: res[k] for k in ("tail_end", "tail_drop", "reps")},
                           assumptions=["treatment-only Cox, exponential event times, the reported HR as input"]))
    return out
