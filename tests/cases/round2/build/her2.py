import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
T=list(range(0,48,2))
LT=[120,109,77,64,59,39,24,19,16,12,10,10,7,7,5,5,2,1,1,0,0,0,0,0]
TA=[117,98,57,39,37,28,19,15,13,12,7,6,3,3,3,3,2,2,0,0,0,0,0,0]
LA=[118,110,70,47,44,34,23,16,15,13,10,8,6,5,3,3,1,1,1,1,1,1,1,0]
def arm(nm,role,n,ev,rt,med):
    return {"arm":nm,"role":role,"n_randomized":n,"events":ev,"risk_table":{"times":T,"at_risk":rt},"median":med}
E=[{"name":"PFS LAP+TRAS+AI vs TRAS+AI","arms":[arm("LAP+TRAS+AI","arm1",120,62,LT,{"value":"11","lo":"8.3","hi":"13.8"}),arm("TRAS+AI","arm0",117,75,TA,{"value":"5.7","lo":"5.5","hi":"8.4"})],
    "hr_rows":[hr("PFS LAP+TRAS+AI vs TRAS+AI","0.62","0.45","0.88","0.0064",62,75,cov=False,src="Fig 2/text",n1=120,n0=117)]},
   {"name":"PFS LAP+AI vs TRAS+AI","arms":[arm("LAP+AI","arm1",118,74,LA,{"value":"8.3","lo":"5.8","hi":"11.2"}),arm("TRAS+AI","arm0",117,75,TA,{"value":"5.7","lo":"5.5","hi":"8.4"})],
    "hr_rows":[hr("PFS LAP+AI vs TRAS+AI","0.71","0.51","0.98","0.0361",74,75,cov=False,src="Fig 2/text",n1=118,n0=117)]},
   {"name":"OS","hr_rows":[hr("OS LAP+TRAS+AI vs TRAS+AI","0.60","0.35","1.04","0.070",21,30,cov=False,src="Fig 4",n1=120,n0=117),
                           hr("OS LAP+AI vs TRAS+AI","0.82","0.49","1.36","0.440",31,30,cov=False,src="Fig 4",n1=118,n0=117)]},
   {"name":"PFS sensitivity","hr_rows":[hr("PFS sens: new therapy as event","0.65","0.47","0.91",src="text"),hr("PFS sens: non-radiologic PD","0.64","0.46","0.89",None,65,77,src="text"),
     hr("PFS Cox adjusted","0.56","0.394","0.794",src="text"),hr("PFS central HER2 FISH/IHC","0.62","0.39","0.99",src="text"),hr("PFS central FISH","0.58","0.35","0.95",src="text"),
     hr("PFS HER2+/HR+ central","0.73","0.43","1.24",src="text")]}]
R=[("CR",[6,1,8],["5",None,"7"]),("PR",[32,15,14],["27","13","12"]),("SD",[52,53,62],["43","45","53"]),("PD",[18,36,28],["15","31","24"]),("ORR",[38,16,22],["31.7","13.7","18.6"])]
N=[120,117,118];A=["LAP+TRAS+AI","TRAS+AI","LAP+AI"]
counts=[cnt(f"{k} {A[i]}",c[i],N[i],p[i],"Table 2") for k,c,p in R for i in range(3) if p[i]]
counts+=[cnt(f"PFS events {A[i]}",e,N[i],p,"Fig 2") for i,(e,p) in enumerate([(62,"52"),(75,"64"),(74,"63")])]
counts+=[cnt(f"OS deaths {A[i]}",e,N[i],p,"Fig 4") for i,(e,p) in enumerate([(21,"18"),(30,"26"),(31,"26")])]
pcis=[{"label":f"ORR {A[i]}","x":x,"n":N[i],"lo":lo,"hi":hi,"unit":"%"} for i,(x,lo,hi) in enumerate([(38,"23.5","40.8"),(16,"8.0","21.3"),(22,"12.1","26.9")])]
parts=[{"label":f"CR+PR = ORR {A[i]}","overall":{"n":R[4][1][i]},"rows":[{"sub":"CR","n":R[0][1][i]},{"sub":"PR","n":R[1][1][i]}]} for i in range(3)]
ext={"paper":{"id":"retracted_alternative_jco2018","citation":"Johnston SRD et al. ALTERNATIVE. JCO 2018;36:741 (retracted 2020)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"prop_cis":pcis,"partitions":parts}}
save("retracted_alternative_jco2018",ext)
