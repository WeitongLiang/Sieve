import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
def c3(name,a,b,c,src="Table 1"):
    return {"name":name,"type":"continuous","values":[{"mean":a[0],"sd":a[1]},{"mean":b[0],"sd":b[1]},{"mean":c[0],"sd":c[1]}],"source":src}
def b3(name,cs,ps): return {"name":name,"type":"categorical","levels":[{"level":name,"counts":cs,"pcts":ps}],"source":"Table 1"}
N=[89,86,88]
rt=lambda r:{"times":[0,6,12,18,24,30,36],"at_risk":r}
L={"arm":"Losartan","n_randomized":89,"events":20,"risk_table":rt([89,88,84,79,65,59,47])}
T={"arm":"Trandolapril","n_randomized":86,"events":20,"risk_table":rt([86,85,83,75,72,63,58])}
C={"arm":"Combination","n_randomized":88,"events":10,"risk_table":rt([88,87,86,83,76,73,67])}
def arm(a,role): d=dict(a); d["role"]=role; return d
E=[{"name":"Combination vs losartan","arms":[arm(C,"arm1"),arm(L,"arm0")],
    "hr_rows":[hr("Primary, combination vs losartan","0.40","0.17","0.69","0.016",10,20,cov=False,src="Abstract/Results",n1=85,n0=86)]},
   {"name":"Combination vs trandolapril","arms":[arm(C,"arm1"),arm(T,"arm0")],
    "hr_rows":[hr("Primary, combination vs trandolapril","0.38","0.18","0.63","0.018",10,20,cov=False,src="Abstract/Results",n1=85,n0=85)]},
   {"name":"Table 2/3 (no event counts)","hr_rows":[
    hr("Combination (multivariable, Table 2)","0.38","0.18","0.63","0.011",src="Table 2"),
    hr("Age per 10 y","1.30","1.03","2.29","0.009",src="Table 2"),
    hr("Baseline GFR >=45 vs <45","1.80","1.02","2.99","0.021",src="Table 2"),
    hr("Change in proteinuria per 10%","0.58","0.24","0.88","0.022",src="Table 2"),
    hr("Antiproteinuric response","0.81","0.21","0.91","0.039",src="Table 2"),
    hr("Diuretics","0.80","0.30","0.94","0.043",src="Table 2"),
    hr("Overall (Table 3)","0.34","0.19","2.68","0.031",cov=False,src="Table 3"),
    hr("Proteinuria <1 g","0.69","0.22","2.28","0.049",cov=False,src="Table 3"),
    hr("Proteinuria 1-3 g","0.33","0.19","0.74","0.029",cov=False,src="Table 3"),
    hr("Proteinuria >=3 g","0.40","0.21","0.84","0.033",cov=False,src="Table 3")]}]
counts=[cnt("Primary combination",10,85,"11","Results"),cnt("Primary losartan",20,86,"23","Results"),cnt("Primary trandolapril",20,85,"23","Results"),
 cnt("ESRD combination",1,85,"1"),cnt("ESRD losartan",3,86,"3"),cnt("ESRD trandolapril",7,85,"8"),
 cnt("GN combination",6,58,"10"),cnt("GN trandolapril",15,56,"27"),cnt("GN losartan",13,57,"23"),
 cnt("Nephrosclerosis a",1,15,"7"),cnt("Nephrosclerosis b",2,16,"13"),cnt("Nephrosclerosis c",1,15,"7"),
 cnt("Biopsy",214,263,"81"),cnt("IgA",131,263,"50"),cnt("FSGS",36,263,"14"),cnt("Membranous",28,263,"11"),cnt("MPGN",21,263,"8"),
 cnt("Run-in low responders",39,301,"13"),cnt("Run-in adverse effects",26,301,"9"),cnt("Run-in poor adherence",12,301,"4"),
 cnt("CCB use",242,263,"92"),cnt("Diuretic use",163,263,"62"),cnt("Alpha-blocker use",139,263,"58")]
cats={"Glomerular":([58,56,57],"65 65 65"),"Hypertensive":([15,16,15],"17 19 17"),"PKD/interstitial":([3,5,4],"3 6 5"),"Unknown":([13,9,12],"15 10 14"),
 "Proteinuria >=3":([20,18,20],"22 21 23"),"Proteinuria 1-3":([35,36,35],"39 42 40"),"Proteinuria <1":([34,32,33],"38 37 38"),
 "Hypertension":([80,79,81],"90 93 92"),"Low responders":([11,10,11],"13 12 13"),"ACE DD":([9,11,10],"11 13 11"),"ACE ID":([44,41,42],"49 48 48"),"ACE II":([36,34,36],"40 39 41")}
V=[]
for k,(cs,ps) in cats.items():
    ps=ps.split()
    for i,a in enumerate(["losartan","trandolapril","combination"]): counts.append(cnt(f"{k} {a}",cs[i],N[i],ps[i],"Table 1"))
    V.append(b3(k,cs,ps))
V.append({"name":"Male","type":"categorical","levels":[{"level":"Male","counts":[48,46,47]}],"source":"Table 1"})
for nm,a,b,c in [("Age",("44.8","4.8"),("45.9","5.8"),("45.2","4.9")),("Creatinine",("265","10.3"),("267","9.5"),("271","9.9")),
 ("GFR",("38.4","4.0"),("37.9","3.7"),("37.5","3.9")),("Proteinuria",("2.4","1.1"),("2.5","1.2"),("2.5","1.1")),
 ("Urea excretion",("5.1","1.4"),("5.2","1.5"),("5.4","1.8")),("Na excretion",("140.5","13.2"),("145.5","14.2"),("143.6","13.6")),
 ("SBP",("130.0","9.3"),("129.9","10.2"),("130.3","10.5")),("DBP",("74.3","5.6"),("75.9","4.9"),("75.1","5.1")),
 ("Cholesterol",("5.01","0.15"),("4.99","1.8"),("5.11","1.7")),("TG",("1.34","0.78"),("1.24","0.69"),("1.32","0.76")),
 ("Potassium",("4.7","0.9"),("4.5","0.8"),("4.6","0.8")),("FBG",("89","7"),("88","6"),("87","7"))]:
    V.append(c3(nm,a,b,c))
parts=[{"label":f"Renal disease categories {a}","overall":{"n":N[i]},"rows":[{"sub":k,"n":cats[k][0][i]} for k in ["Glomerular","Hypertensive","PKD/interstitial","Unknown"]]} for i,a in enumerate(["losartan","trandolapril","combination"])]
parts+=[{"label":f"Sex {a}","overall":{"n":N[i]},"rows":[{"sub":"M","n":m},{"sub":"F","n":f}]} for i,(a,m,f) in enumerate([("losartan",48,41),("trandolapril",46,40),("combination",47,41)])]
parts+=[{"label":"Run-in exclusions","overall":{"n":38},"rows":[{"sub":"AE","n":26},{"sub":"adherence","n":12}]},
 {"label":"Randomised","overall":{"n":263},"rows":[{"sub":"L","n":89},{"sub":"T","n":86},{"sub":"C","n":88}]},
 {"label":"ESRD (text 'these 11 patients')","overall":{"n":11},"rows":[{"sub":"C","n":1},{"sub":"L","n":3},{"sub":"T","n":7}]},
 {"label":"AE total losartan","overall":{"n":11},"rows":[{"sub":s,"n":v} for s,v in zip("abcdefghi",[1,0,1,1,0,4,1,2,1])]},
 {"label":"AE total trandolapril","overall":{"n":19},"rows":[{"sub":s,"n":v} for s,v in zip("abcdefghi",[0,1,1,0,1,8,5,2,1])]},
 {"label":"AE total combination","overall":{"n":18},"rows":[{"sub":s,"n":v} for s,v in zip("abcdefghi",[0,1,1,0,1,7,5,2,1])]}]
cross=[{"label":"Glomerular denominator, combination (text 6/58 vs Table 1 57)","values":{"text":"58","Table 1":"57"}},
 {"label":"Glomerular denominator, losartan (text 13/57 vs Table 1 58)","values":{"text":"57","Table 1":"58"}}]
ext={"paper":{"id":"retracted_cooperate_lancet2003","citation":"Nakao N et al. COOPERATE. Lancet 2003;361:117 (retracted 2009)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":parts,"cross_refs":cross},
 "baseline":{"arms":["Losartan","Trandolapril","Combination"],"n":N,"variables":V}}
save("retracted_cooperate_lancet2003",ext)
