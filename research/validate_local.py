"""Stress tests of the actual local forest and reverse KM routines. NumPy only."""
import sys,csv,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from censor_grid import censor_test
from forest_local import forest

def test_forest(R=10000, four=False):
    # Standard errors from LungTIME OS liver metastasis rows, shared HR of 0.42.
    s=np.log(np.array([.62/.29,1.55/.10]))/3.919927969
    hr,part,name=.42,'liver','local_Q'
    if four:
        # LungTIME PFS, PD-L1 categories including the unknown group.
        s=np.log(np.array([.50/.19,.72/.41,.95/.23,1.70/.17]))/3.919927969
        hr,part,name=.40,'PD-L1','local_Q_four'
    z=np.random.default_rng(4881).standard_normal((R,len(s)))
    for scale in (1.,.75,.5,.25):
        hits=match=miss=0
        for values in math.log(hr)+s*z*scale:
            rows=[dict(partition=part,hr=round(math.exp(x),2),
                       lo=round(math.exp(x-1.959964*u),2),hi=round(math.exp(x+1.959964*u),2))
                  for x,u in zip(values,s)]
            r=forest(dict(hr_rows=rows))[0][0]
            hits+=int(r.get('p_marginal',1)<=.05)
            match+=int(r.get('skip')=='printed match')
            miss+=int(r.get('skip')=='unavailable estimate')
        yield [name,scale,R,R-match-miss,hits,match,miss]

def generate(n,f,c,rng):
    y=[n];s=1.;km=[]
    for j,(a,b) in enumerate(zip(f,c)):
        # Independent latent exponential clocks, administrative at final cutoff.
        t=rng.exponential(1/a,y[-1])
        drop=rng.exponential(1/b,y[-1])
        ends=np.minimum(t,drop)
        ix=np.argsort(ends)
        ix=ix[ends[ix]<1.]
        ranks=y[-1]-np.arange(len(ix))
        event=t[ix]<drop[ix]
        s*=np.prod(1.-1./ranks[event])
        y.append(y[-1]-len(ix))
        km.append(dict(t=12*(j+1),S=round(s*100,1)))
    return dict(n_randomized=n,landmarks=km,risk_table=dict(times=[0,12,24],at_risk=y))

def reverse(R=1000,B=199):
    # Actual CheckMate 816 sample size, illustrative event and censoring hazards.
    for label,c in [('equal',[.15,.15]),('1.5x',[.225,.225]),('2x',[.3,.3]),('reversal',[.30,.075])]:
        hits=used=0
        rng=np.random.default_rng(4082)
        for i in range(R):
            arms=[generate(179,[.25,.25],c,rng),generate(179,[.40,.40],[.15,.15],rng)]
            r,_=censor_test(arms,B,101010+i)
            used+=int('p_boot' in r)
            hits+=int(r.get('p_boot',1)<=.05)
        yield ['bootstrap',label,R,used,hits,0,R-used]

def sparse_censor(R=1000,B=199):
    # Calibrate using the actual NIAGARA OS sample sizes and fitted interval hazards.
    f1=-np.log([.895,.822/.895])
    f0=-np.log([.865,.752/.865])
    pooled=np.array([.03214409003219986,.011864944959688317])
    for label,c1,c0 in [('equal',pooled,pooled),('2x',2*pooled,pooled),
                         ('fitted',[.01912157,.01601279],[.04563232,.00733153])]:
        hits=used=0
        rng=np.random.default_rng(48383)
        for i in range(R):
            arms=[generate(533,f1,c1,rng),generate(530,f0,c0,rng)]
            r,_=censor_test(arms,B,400008+i)
            used+=int('p_boot' in r)
            hits+=int(r.get('p_boot',1)<=.05)
        yield ['bootstrap_sparse',label,R,used,hits,0,R-used]

if __name__=='__main__':
    with open(Path(__file__).parent/'direct'/'validation.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('test scenario trials numeric_tail hits printed_match unavailable'.split())
        for fn in (test_forest,reverse,lambda:test_forest(four=True),sparse_censor):
            for line in fn():
                print(line,flush=True)
                writer.writerow(line)
                f.flush()
