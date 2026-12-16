"""Conditional calibration using independent trial replicates and freshly fitted HRs."""
from pathlib import Path
import sys, math, csv
import numpy as np
from statistics import NormalDist
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from cox_gap import rates, risks, refit, simulate_widths

def validate(n,d,h,mode,R=1000,B=199):
    # Keep the published allocation and event totals. Unknown event ordering is random.
    data=np.random.default_rng(612015+sum(d)+(mode=='drop'))
    ref=np.random.default_rng(8827+sum(d))
    z=NormalDist().inv_cdf(.975)
    a,b=risks(*n,*d,data,R,mode,rates(n,sum(d),h,mode))
    beta,info,ok=refit(a,b,d[0])
    assert ok.all()
    factors=np.array([1,.98,.95,.90])
    tally=np.zeros((4,4),int)
    for u,I in zip(beta,info):
        hr=round(math.exp(u),2)
        w=factors*z/math.sqrt(I)
        lo=np.round(np.exp(u-w),2)
        hi=np.round(np.exp(u+w),2)
        width=hi/lo
        tails=[]
        for m in ('end','drop'):
            W=simulate_widths(n,d,hr,m,z,(2,2),ref,B)
            tails.append((1+(W[:,None]<=width+1e-12).sum(axis=0))/(B+1))
        flags=np.array(tails)<=.05
        above=(2*z/np.log(width))**2>d[0]*d[1]/sum(d)
        tally+=np.array([flags[0],flags[1],flags.all(axis=0),above])
    for j,f in enumerate(factors):
        yield [*n,*d,h,mode,round(1-f,2),R,B,*tally[:,j]]

if __name__=='__main__':
    target=Path(__file__).parent/'direct'/'cox_validation.csv'
    with open(target,'w',newline='') as fh:
        out=csv.writer(fh)
        out.writerow('n1 n0 d1 d0 true_hr scenario shrinkage trials inner_sim end_hits drop_hits both_hits above_cap'.split())
        for n,d,h in [((120,117),(62,75),.7),((85,85),(83,85),.7)]:
            for mode in ('end','drop'):
                for line in validate(n,d,h,mode):
                    out.writerow(line)
                    print(line,flush=True)
                fh.flush()
