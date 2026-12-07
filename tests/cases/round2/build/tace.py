import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
N=[95,100,96]; A=["TACE","RFA","TACE-RFA"]
def c3(name,*v): return {"name":name,"type":"continuous","values":[{"mean":m,"sd":s} for m,s in v],"source":"Table 1"}
def cat(name,levels):
    return {"name":name,"type":"categorical","levels":[{"level":l,"counts":c,"pcts":p} for l,c,p in levels],"source":"Table 1"}
CAT={"Sex":[("Male",[66,77,69],["69","77","72"]),("Female",[29,23,27],["31","23","28"])],
"Liver disease":[("HBV",[69,72,63],["73","72","66"]),("HCV",[19,18,22],["20","18","23"]),("Other",[7,10,11],["7","10","11"])],
"No. of tumours":[("1",[43,45,43],["45","45","45"]),("2",[32,33,31],["34","33","32"]),("3",[20,22,22],["21","22","23"])],
"Size range":[("3.1-5",[46,48,46],["48","48","48"]),("5.1-7",[44,45,44],["46","45","46"]),(">7",[5,7,6],["5","7","6"])],
"AFP":[("<100",[32,32,33],["34","32","34"]),("100-200",[13,17,13],["14","17","14"]),("201-400",[12,13,13],["13","13","14"]),(">400",[38,38,37],["40","38","39"])],
"Ascites":[("Yes",[16,15,16],["17","15","17"])],"Child-Pugh":[("A",[57,60,55],["60","60","57"]),("B",[38,40,41],["40","40","43"])],
"Pain":[("Yes",[13,14,14],["14","14","15"])],"Constitutional":[("Yes",[16,16,16],["17","16","17"])],
"Performance status":[("0",[74,78,73],["78","78","76"]),("1",[6,15,16],["6","15","17"]),("2",[6,15,7],["6","15","7"])],
"Okuda":[("I",[62,66,63],["65","66","66"]),("II",[33,34,33],["35","34","34"])],"CLIP":[("0-1",[54,58,55],["57","58","57"]),("2-4",[41,42,41],["43","42","43"])]}
V=[cat(k,v) for k,v in CAT.items() if k!="Performance status"]
V+=[c3("Age",("63.5","5.5"),("63.9","5.4"),("63.8","5.6")),c3("Main tumour size",("4.92","1.31"),("4.98","1.35"),("4.96","1.34")),
 c3("Bilirubin",("1.21","0.38"),("1.24","0.36"),("1.22","0.37")),c3("AST",("62.93","19.42"),("64.08","19.21"),("63.18","18.90")),
 c3("ALT",("88.84","31.00"),("90.43","31.48"),("89.57","31.45")),c3("Albumin",("3.69","0.52"),("3.67","0.49"),("3.66","0.49")),
 c3("AKP",("185.36","77.34"),("187.63","78.06"),("187.70","76.31")),c3("GGT",("119.67","30.07"),("120.17","29.74"),("120.23","29.97")),
 c3("BUN",("14.15","3.16"),("14.28","3.19"),("14.33","3.45")),c3("Platelets",("102.7","27.7"),("102.3","25.3"),("102.5","27.0")),
 c3("Prothrombin activity",("75.20","8.65"),("74.77","8.69"),("75.30","8.51"))]
counts=[]
for k,lv in CAT.items():
    for l,c,p in lv:
        for i in range(3): counts.append(cnt(f"{k} {l} {A[i]}",c[i],N[i],p[i],"Table 1"))
parts=[]
for k in ["Sex","Liver disease","No. of tumours","Size range","AFP","Child-Pugh","Okuda","CLIP","Performance status"]:
    for i in range(3):
        parts.append({"label":f"{k} {A[i]}","overall":{"n":N[i]},"rows":[{"sub":l,"n":c[i]} for l,c,_ in CAT[k]],"source":"Table 1",
                      "exhaustive": k!="Performance status"})
U=[[29,14],[30,15],[29,14]]; M=[[16,36],[17,38],[16,37]]
for i in range(3):
    parts.append({"label":f"Uninodular size split {A[i]} (= no. tumours 1)","overall":{"n":CAT['No. of tumours'][0][1][i]},"rows":[{"sub":"3.1-5","n":U[i][0]},{"sub":">5","n":U[i][1]}]})
    parts.append({"label":f"Size 3.1-5 {A[i]}: Table 1 size range vs uni+multinodular 3.1-5","overall":{"n":CAT['Size range'][0][1][i]},"rows":[{"sub":"uni","n":U[i][0]},{"sub":"multi","n":M[i][0]}]})
    parts.append({"label":f"Size >5 {A[i]}: Table 1 size range 5.1-7 + >7 vs uni+multinodular >5","overall":{"n":CAT['Size range'][1][1][i]+CAT['Size range'][2][1][i]},"rows":[{"sub":"uni","n":U[i][1]},{"sub":"multi","n":M[i][1]}]})
D=[[54,16,7,2,1],[58,17,7,1,1],[40,17,6,2,1]]; DP=[["57","17","7","2","1"],["58","17","7","1","1"],["42","18","6","2","1"]]
tot=[80,84,66]
for i in range(3):
    parts.append({"label":f"Deaths by cause {A[i]} (text total)","overall":{"n":tot[i]},"rows":[{"sub":str(j),"n":d} for j,d in enumerate(D[i])],"source":"Table 2 vs text"})
    for j,d in enumerate(D[i]): counts.append(cnt(f"Death cause {j} {A[i]}",d,N[i],DP[i][j],"Table 2"))
counts+=[cnt("Deaths TACE",80,95,"84","text"),cnt("Deaths RFA",84,100,"84","text"),cnt("Deaths TACE-RFA",66,96,"69","text"),
 cnt("Tumour progression deaths total",152,291,"52","Table 2"),cnt("Liver failure total",50,291,"17"),cnt("Variceal total",20,291,"7"),cnt("Tx-related total",5,291,"2"),cnt("SBP total",3,291,"1"),
 cnt("CR TACE",5,95,"5"),cnt("CR RFA",37,100,"37"),cnt("CR TACE-RFA",53,96,"55"),cnt("OR TACE",56,95,"59"),cnt("OR RFA",69,100,"69"),cnt("OR TACE-RFA",76,96,"79"),
 cnt("Sustained OR TACE",33,95,"35"),cnt("Sustained OR RFA",36,100,"36"),cnt("Sustained OR TACE-RFA",52,96,"54")]
parts.append({"label":"Deaths by cause total","overall":{"n":230},"rows":[{"sub":"prog","n":152},{"sub":"liver","n":50},{"sub":"varix","n":20},{"sub":"tx","n":5},{"sub":"SBP","n":3}]})
rd=[]
def RD(label,x1,n1,x0,n0,est,lo,hi): return {"label":label,"x1":x1,"n1":n1,"x0":x0,"n0":n0,"est":est,"lo":lo,"hi":hi}
km=lambda t,S,lo,hi:{"t":t,"S":S,"lo":lo,"hi":hi}
def arm(nm,role,n,ev,rt,lms,times=[0,12,24,36,48,60]):
    d={"arm":nm,"role":role,"n_randomized":n,"estimator":"km","scale":"percent","risk_table":{"times":times[:len(rt)],"at_risk":rt},"landmarks":lms}
    if ev is not None: d["events"]=ev
    return d
L_T=[km(12,"74","64","81"),km(36,"32","23","41"),km(60,"13","7","21")]; L_R=[km(12,"67","57","75"),km(36,"32","23","42"),km(60,"8","3","16")]
L_C=[km(12,"83","74","89"),km(36,"55","45","65"),km(60,"31","21","41")]
E=[{"name":"OS TACE vs TACE-RFA","arms":[arm("TACE","arm1",95,80,[95,70,48,30,15,8],L_T),arm("TACE-RFA","arm0",96,66,[96,78,65,50,33,22],L_C)],
    "hr_rows":[hr("OS TACE vs TACE-RFA","1.87","1.33","2.63","<0.001",80,66,cov=False,ptest="log-rank",src="text",n1=95,n0=96)]},
   {"name":"OS RFA vs TACE-RFA","arms":[arm("RFA","arm1",100,84,[100,66,48,30,16,4],L_R),arm("TACE-RFA","arm0",96,66,[96,78,65,50,33,22],L_C)],
    "hr_rows":[hr("OS RFA vs TACE-RFA","1.88","1.34","2.65","<0.001",84,66,cov=False,ptest="log-rank",src="text",n1=100,n0=96)]},
   {"name":"OS uninodular","arms":[arm("RFA","arm1",45,None,[45,38,32,21,12,4],[km(12,"87","72","94"),km(36,"50","34","63"),km(60,"15","6","30")]),
                                   arm("TACE-RFA","arm0",43,None,[43,39,35,32,24,17],[km(12,"93","80","98"),km(36,"79","63","88"),km(60,"53","36","68")])],
    "hr_rows":[hr("OS uninodular RFA vs TACE-RFA","2.50","1.42","4.42","0.001",cov=False,ptest="log-rank",src="text")]},
   {"name":"OS multinodular","arms":[arm("TACE","arm1",52,None,[52,29,15,6,3,0],[km(12,"56","41","68"),km(36,"13","6","24"),{"t":60,"S":"0"}]),
                                     arm("TACE-RFA","arm0",53,None,[53,39,30,18,9,5],[km(12,"75","61","85"),km(36,"36","23","49"),km(60,"13","5","24")])],
    "hr_rows":[hr("OS multinodular TACE vs TACE-RFA","1.99","1.31","3.00","<0.001",cov=False,ptest="log-rank",src="text")]},
   {"name":"Other HR","hr_rows":[hr("Cox TACE-RFA vs TACE","2.53","1.78","3.58",src="text"),hr("Cox TACE-RFA vs RFA","2.58","1.82","3.65",src="text"),
     hr("CLIP 0-1 vs 2-4","7.78","5.59","10.83",src="text"),hr("Recurrence TACE vs TACE-RFA","1.82","1.28","2.58","0.001",src="text"),hr("Recurrence RFA vs TACE-RFA","1.90","1.35","2.68","<0.001",src="text")]}]
ext={"paper":{"id":"retracted_tace_rfa_jama2008","citation":"Cheng BQ et al. JAMA 2008;299:1669 (retracted 2009)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":parts},
 "baseline":{"arms":A,"n":N,"variables":V}}
save("retracted_tace_rfa_jama2008",ext)
