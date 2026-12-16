"""Null calibration of B.t1.similarity (Proschan-Shaw L2, rho = 0.75 bound) through
baseline_table_check.run: two arms, k correlated normal variables, rounded means/SDs.
Run: python research/validate_l2.py   (about 2 minutes)."""
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import baseline_table_check as BT
rng=np.random.default_rng(3)
def sim(rho,k=10,n=60,reps=1500,dec=1):
    C=np.full((k,k),rho)+np.eye(k)*(1-rho); L=np.linalg.cholesky(C)
    ps=[]
    for _ in range(reps):
        X=[ (rng.standard_normal((n,k))@L.T)*10+50 for _ in range(2)]
        vars_=[{"name":f"v{j}","type":"continuous","values":[{"mean":f"{X[a][:,j].mean():.{dec}f}","sd":f"{X[a][:,j].std(ddof=1):.{dec}f}"} for a in range(2)]} for j in range(k)]
        f=[x for x in BT.run({"n":[n,n],"variables":vars_}) if x.check=="B.t1.similarity"][0]
        ps.append((f.p_value, f.details["p_independent"]))
    ps=np.array(ps)
    for col,lab in ((0,"rho=0.75 bound"),(1,"independence")):
        print(f"true rho {rho}: {lab:15s} P(p<0.05)={np.mean(ps[:,col]<0.05):.3f}  P(p<0.01)={np.mean(ps[:,col]<0.01):.4f}")
for r in (0.0,0.3,0.6,0.75): sim(r)
