import json
def hr(label,h,lo,hi,p=None,d1=None,d0=None,cov=True,ptest=None,src=None,method="unknown",n1=None,n0=None):
    r=dict(label=label,hr=h,lo=lo,hi=hi,level=95,ci_method=method,covariates=cov,source=src)
    if p is not None: r["p_value"]=p
    if ptest: r["p_test"]=ptest
    if d1 is not None: r.update(events_arm1=d1,events_arm0=d0,events_total=d1+d0)
    if n1: r.update(n_arm1=n1,n_arm0=n0)
    return r
def cont(name,a,b,src="Table 1",bounds=None,n=None):
    v={"name":name,"type":"continuous","values":[{"mean":a[0],"sd":a[1]},{"mean":b[0],"sd":b[1]}],"source":src}
    if bounds: v["bounds"]=bounds
    return v
def binv(name,c,p=None,src="Table 1"):
    l={"level":name,"counts":c}
    if p: l["pcts"]=p
    return {"name":name,"type":"categorical","levels":[l],"source":src}
def cnt(label,num,den,pct,src=None): return {"label":label,"num":num,"den":den,"pct":pct,"source":src}
def save(name,obj): json.dump(obj,open(name+".json","w"),indent=1)
