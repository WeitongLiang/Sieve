import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
SG=[("Overall","Overall"),("Age","<=60"),("Age",">60"),("Sex","Male"),("Sex","Female"),("Smoking","Smoker"),("Smoking","Never"),
("ECOG","0"),("ECOG","1"),("Histology","Squamous"),("Histology","Adeno"),("Stage","IIIC"),("Stage","IV"),("Brain mets","Without"),("Brain mets","With"),
("Liver mets","Without"),("Liver mets","With"),("PD-L1","<1%"),("PD-L1","1-49%"),("PD-L1",">=50%"),("PD-L1","Unknown"),("ICI","Sintilimab"),("ICI","Pembrolizumab"),
("Tumour burden","<80 mm"),("Tumour burden",">=80 mm"),("LDH","<=1 ULN"),("LDH",">1 ULN"),("LIPI","Low"),("LIPI","Medium"),("LIPI","High")]
PFS_HR="0.40 0.29 0.55|0.29 0.18 0.46|0.54 0.35 0.82|0.41 0.30 0.57|0.20 0.07 0.62|0.39 0.28 0.56|0.43 0.22 0.84|0.36 0.21 0.63|0.42 0.29 0.61|0.43 0.29 0.67|0.37 0.23 0.59|0.35 0.17 0.72|0.40 0.28 0.56|0.38 0.27 0.54|0.49 0.20 1.17|0.37 0.21 0.59|1.31 0.48 2.23|0.35 0.19 0.50|0.53 0.41 0.72|0.46 0.23 0.95|0.53 0.17 1.70|0.42 0.30 0.60|0.36 0.18 0.70|0.32 0.21 0.49|0.51 0.33 0.80|0.36 0.25 0.52|0.51 0.28 0.93|0.37 0.25 0.56|0.47 0.28 0.79|0.33 0.10 1.13"
PFS_EV="172/210 82/100 90/110 154/190 18/20 137/171 35/39 57/70 115/140 93/116 79/94 34/41 138/169 149/181 23/29 156/194 16/16 75/88 54/60 32/48 12/14 134/162 38/48 93/111 79/99 127/152 45/58 101/121 58/72 13/17"
OS_HR="0.42 0.29 0.60|0.34 0.20 0.60|0.49 0.30 0.80|0.42 0.29 0.62|0.38 0.12 1.24|0.38 0.25 0.58|0.62 0.29 1.37|0.32 0.17 0.61|0.48 0.31 0.75|0.34 0.21 0.56|0.52 0.31 0.87|0.31 0.13 0.75|0.45 0.30 0.68|0.40 0.27 0.60|0.55 0.22 1.37|0.42 0.29 0.62|0.40 0.10 1.55|0.32 0.20 0.59|0.40 0.21 0.76|0.57 0.23 1.40|0.30 0.05 1.77|0.44 0.29 0.66|0.34 0.15 0.76|0.34 0.20 0.59|0.48 0.29 0.77|0.43 0.28 0.66|0.39 0.19 0.81|0.43 0.26 0.69|0.46 0.25 0.85|0.25 0.05 1.17"
OS_EV="126/210 58/100 68/110 113/190 13/20 100/171 26/39 42/70 84/140 67/116 59/94 22/41 104/169 106/181 20/29 113/194 13/16 58/88 40/60 20/48 8/14 99/162 27/48 63/111 63/99 91/152 35/58 71/121 43/72 12/17"
def rows(ep,hrs,evs):
    out=[]
    for (p,s),h,e in zip(SG,hrs.split("|"),evs.split()):
        a,b,c=h.split(); d,n=map(int,e.split("/"))
        r=dict(label=f"{ep} / {p} / {s}",partition=p,subgroup=s,events_total=d,n_total=n,hr=a,lo=b,hi=c,level=95,ci_method="unknown",covariates=False,source=f"Fig {2 if ep=='PFS' else 3}b")
        if p=="Overall": r["p_value"]="<0.001"
        out.append(r)
    return out
def parts(ep,evs):
    ev=[tuple(map(int,e.split("/"))) for e in evs.split()]
    out=[]; tot=ev[0]
    for p in dict.fromkeys(x for x,_ in SG[1:]):
        idx=[i for i,(q,_) in enumerate(SG) if q==p]
        out.append({"label":f"{ep} forest: {p}","overall":{"events":tot[0],"n":tot[1]},"rows":[{"sub":SG[i][1],"events":ev[i][0],"n":ev[i][1]} for i in idx],"source":"Fig b"})
    return out
T=[0,3,6,9,12,15,18,21,24,27,30,33,36]
E=[{"name":"PFS","hr_rows":rows("PFS",PFS_HR,PFS_EV),"arms":[
   {"arm":"Early ToD","role":"arm1","n_randomized":105,"risk_table":{"times":T,"at_risk":[105,103,81,69,50,41,34,28,26,18,10,5,0]},"scale":"percent","median":{"value":"11.3","lo":"9.2","hi":"13.4"},
    "landmarks":[{"t":12,"S":"47.6","lo":"39.0","hi":"58.2"}]},
   {"arm":"Late ToD","role":"arm0","n_randomized":105,"risk_table":{"times":T,"at_risk":[105,93,49,33,20,11,9,5,2,1,1,1,0]},"scale":"percent","median":{"value":"5.7","lo":"5.2","hi":"6.2"},
    "landmarks":[{"t":12,"S":"19.0","lo":"12.8","hi":"28.3"}]}]},
   {"name":"OS","hr_rows":rows("OS",OS_HR,OS_EV),"arms":[
   {"arm":"Early ToD","role":"arm1","n_randomized":105,"risk_table":{"times":T,"at_risk":[105,104,101,97,93,80,73,66,49,39,20,10,0]},"median":{"value":"28.0"}},
   {"arm":"Late ToD","role":"arm0","n_randomized":105,"risk_table":{"times":T,"at_risk":[105,101,99,90,74,50,41,33,20,10,6,2,0]},"median":{"value":"16.8","lo":"13.7","hi":"19.9"}}]}]
ext={"paper":{"id":"retracted_lungtime_natmed2025","citation":"Huang Z et al. LungTIME-C01. Nat Med 2025 (retracted)","set":"retracted"},
 "endpoints":E,"consistency":{"partitions":parts("PFS",PFS_EV)+parts("OS",OS_EV)}}
save("retracted_lungtime_natmed2025",ext)
