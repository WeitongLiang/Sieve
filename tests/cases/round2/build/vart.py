import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from helpers import *
N1,N0=510,511
T5=[("Primary",21,21,"1.0","0.6","2.0","0.8432"),("Stroke",10,10,"1.0","0.4","2.4","0.8445"),("AMI",2,1,"2.0","0.2","22.0","0.6673"),
("Angina",2,2,"1.0","0.1","0.7","0.9313"),("Heart failure",3,1,"3.0","0.3","28.8","0.7331"),("Dialysis or creatinine doubling",2,4,"0.5","0.1","2.72","0.5448"),
("Creatinine doubling",2,3,"0.7","0.1","3.9","0.8976"),("All-cause mortality",2,3,"0.7","0.1","4.0","0.8865")]
H=[hr("Primary (Fig 3)","1.0","0.57","1.97","0.843",21,21,src="Fig 3 / text",n1=N1,n0=N0)]
H+=[hr(f"{a} (Table 5)",h,l,u,p,d1,d0,src="Table 5",n1=N1,n0=N0) for a,d1,d0,h,l,u,p in T5]
P=[("Primary",21,21,"4.1","4.1"),("Sudden death",0,0,"0.0","0.0"),("Stroke",10,10,"2.0","2.0"),("AMI",2,1,"0.4","0.2"),("Angina",2,2,"0.4","0.4"),
("Heart failure",3,1,"0.6","0.2"),("Dialysis or creatinine doubling",2,4,"0.4","0.8"),("Transition to dialysis",0,1,"0.4","0.2"),
("Creatinine doubling",2,3,"0.4","0.6"),("All-cause mortality",2,3,"0.4","0.6")]
counts=[]
for a,x,y,p,q in P: counts+= [cnt(f"{a} valsartan",x,N1,p,"Table 5"),cnt(f"{a} amlodipine",y,N0,q,"Table 5")]
AE=[("Dizziness",4,2,"0.8","0.4","0.41"),("Headache",4,0,"0.8","0.0","0.05"),("Drowsiness",1,0,"0.2","0.0","0.32"),("Hot flash",1,2,"0.2","0.4","0.56"),
("Palpitations",1,0,"0.2","0.0","0.16"),("Hypotemperature",1,0,"0.2","0.0","0.32"),("Sweat",1,0,"0.2","0.0","0.32"),("Edema",1,3,"0.2","0.6","0.32"),
("Abdominal fullness",1,0,"0.2","0.0","0.32"),("GI bleeding",1,0,"0.2","0.0","0.32"),("Heart burn",1,0,"0.2","0.0","0.32"),("Malaise",1,0,"0.2","0.0","0.32"),
("Rash",4,0,"0.8","0.0","0.05"),("Alopecia",1,0,"0.2","0.0","0.32")]
tests=[]
for a,x,y,p,q,pv in AE:
    counts+=[cnt(f"AE {a} valsartan",x,N1,p,"Table 4"),cnt(f"AE {a} amlodipine",y,N0,q,"Table 4")]
    tests.append({"label":f"AE {a}","type":"chi2","table":[[x,N1-x],[y,N0-y]],"p":pv,"source":"Table 4"})
counts+=[cnt("AE total valsartan",25,N1,"4.9","Table 4"),cnt("AE total amlodipine",7,N0,"1.4","Table 4"),
 cnt("BP target valsartan",261,N1,"51","Results"),cnt("BP target amlodipine",280,N0,"55","Results"),
 cnt("New diabetes valsartan",8,473,"1.7","Table 6"),cnt("New diabetes amlodipine",16,465,"3.4","Table 6")]
parts=[{"label":"AE total (patients) vs listed AE rows, valsartan","overall":{"n":25},"rows":[{"sub":a,"n":x} for a,x,*_ in AE],"exhaustive":False,"source":"Table 4"},
 {"label":"AE total (patients) vs listed AE rows, amlodipine","overall":{"n":7},"rows":[{"sub":a,"n":y} for a,_,y,*_ in AE],"exhaustive":False,"source":"Table 4"},
 {"label":"Renal composite valsartan","overall":{"n":2},"rows":[{"sub":"dialysis","n":0},{"sub":"creatinine","n":2}],"exhaustive":False},
 {"label":"Renal composite amlodipine","overall":{"n":4},"rows":[{"sub":"dialysis","n":1},{"sub":"creatinine","n":3}],"exhaustive":False},
 {"label":"Person-years","overall":{"n":3390},"rows":[{"sub":"valsartan","n":1742},{"sub":"amlodipine","n":1648}],"source":"Results"},
 {"label":"Diabetes baseline split, valsartan","overall":{"n":510},"rows":[{"sub":"+","n":37},{"sub":"-","n":473}]},
 {"label":"Diabetes baseline split, amlodipine","overall":{"n":511},"rows":[{"sub":"+","n":46},{"sub":"-","n":465}]}]
rates=[]  # mean follow-up 3.4 y vs PT/N 3.32: follow-up may include post-event time; not checkable
ratios=[{"label":"New-onset diabetes OR","type":"or","a":8,"n1":473,"b":16,"n0":465,"est":"0.47","lo":"0.20","hi":"1.11","source":"Table 6"}]
cross=[{"label":"Monotherapy at end, valsartan (text vs Table 3 36 mo 55.9+13.3)","values":{"text":"69.2","table":"69.2"}}]
rtv={"times":[0,12,24,36,48],"at_risk":[510,452,432,386,328]}; rta={"times":[0,12,24,36,48],"at_risk":[511,460,444,397,338]}
arms=[{"arm":"Valsartan","role":"arm1","n_randomized":510,"events":21,"risk_table":rtv,"person_time":"1742","time_units_per_year":12},
      {"arm":"Amlodipine","role":"arm0","n_randomized":511,"events":21,"risk_table":rta,"person_time":"1648","time_units_per_year":12}]
V=[binv("Men",[290,294],["56.9","57.5"]),cont("Age",("60","12"),("60","11")),cont("BMI",("25","4"),("24","3")),
 binv("Current smoker",[108,107],["21.2","20.9"]),binv("CAD",[18,17],["3.5","3.3"]),binv("Heart failure",[1,7],["0.2","1.4"]),
 binv("Diabetes",[37,46],["7.3","9.0"]),binv("Hyperlipidaemia",[136,145],["26.7","28.4"]),binv("LVH",[117,119],["22.9","23.3"]),
 binv("Prior antihypertensive",[235,233],["46.1","45.6"]),cont("SBP",("158","19"),("158","18")),cont("DBP",("93","13"),("94","13")),
 cont("EF",("63","9"),("63","9")),cont("HDL",("58","27"),("58","16")),cont("LDL",("127","34"),("124","33")),cont("TG",("139","103"),("147","90")),
 cont("FPG",("106","24"),("107","25")),cont("HbA1c",("5.4","0.9"),("5.4","1.2")),cont("Creatinine",("0.76","0.18"),("0.76","0.21"))]
for k,a,b,p,q in [("ACEI",29,22,"6","4"),("CCB",138,135,"27","26"),("Alpha-blocker",4,7,"1","1"),("Beta-blocker",16,22,"3","4"),("Diuretic",12,13,"2","3"),
 ("ARB",47,51,"9","10"),("Statin",56,50,"11","10"),("Fibrate",8,4,"2","1"),("OHA",16,16,"3","3"),("Anticoagulant",9,16,"2","3")]:
    V.append(binv(k,[a,b],[p,q],"Table 2"))
ext={"paper":{"id":"retracted_vart_hypertensres2011","citation":"Narumi H et al. VART. Hypertens Res 2011;34:62 (retracted)","set":"retracted"},
 "endpoints":[{"name":"Primary composite","hr_rows":H,"arms":arms}],
 "consistency":{"counts":counts,"partitions":parts,"tests":tests,"rates":rates,"ratios":ratios,"cross_refs":cross},
 "baseline":{"arms":["Valsartan","Amlodipine"],"n":[510,511],"variables":V}}
save("retracted_vart_hypertensres2011",ext)
