import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
NS=[(575,575),(549,555),(492,493),(343,336),(206,197)]; TL=["after allocation","month 12","month 24","month 36","month 48"]
T2={"Beta-blockers":"107 19 110 19 138 25 142 26 126 26 134 27 83 24 98 29 48 23 57 29",
"Alpha-blockers":"13 2 14 2 36 7 18 3 33 7 19 4 20 6 13 4 10 5 10 5",
"Aldosterone blockers":"14 2 8 1 14 3 15 3 10 2 14 3 10 3 8 2 5 2 4 2",
"Thiazides":"15 3 5 1 64 12 24 4 68 14 29 6 57 17 26 8 33 16 17 9",
"Other diuretics":"19 3 22 4 23 4 24 4 23 5 25 5 12 4 18 5 8 4 12 6",
"Discontinuation":"14 2 15 3 77 14 66 12 65 13 65 13 62 18 49 15 40 19 35 18",
"Monotherapy":"441 77 442 77 328 60 347 63 280 57 286 58 185 54 180 54 108 52 113 57",
"Sulfonylurea":"141 25 133 23 133 24 126 23 118 24 127 26 89 26 82 24 43 21 52 26",
"Insulin":"40 7 37 6 30 6 28 5 24 5 23 5 14 4 14 4 7 3 10 5",
"Other hypoglycaemic":"216 38 211 37 241 44 252 45 229 47 252 51 201 59 208 62 102 50 123 62",
"Aspirin":"157 27 162 28 149 27 160 29 136 28 153 31 89 26 94 28 44 21 59 30",
"Statins":"227 40 217 38 230 42 231 42 220 45 225 46 148 43 159 47 90 44 91 46"}
counts=[]
for k,s in T2.items():
    v=s.split()
    for t in range(5):
        for a in range(2):
            c,p=int(v[4*t+2*a]),v[4*t+2*a+1]
            counts.append(cnt(f"{k} {TL[t]} {'valsartan' if a==0 else 'amlodipine'}",c,NS[t][a],p,"Table 2"))
T3=[("Composite",54,"9.4","27.4",56,"9.7","28.5","0.97","0.66","1.40","0.85"),
("AMI",7,"1.2","3.6",3,"0.5","1.5","2.33","0.60","9.01","0.22"),
("Stroke",13,"2.3","6.6",16,"2.8","8.1","0.81","0.39","1.68","0.57"),
("Ischaemic stroke",10,"1.7","5.1",11,"1.9","5.6","0.90","0.38","2.12","0.81"),
("ICH",2,"0.3","1.0",4,"0.7","2.0","0.50","0.09","2.74","0.43"),
("SAH",1,"0.2","0.5",1,"0.2","0.5","1.00","0.06","16.1","0.997"),
("Coronary revascularisation",29,"5.0","14.7",26,"4.5","13.2","1.12","0.66","1.90","0.68"),
("HF admission",3,"0.5","1.5",15,"2.6","7.6","0.20","0.06","0.69","0.012"),
("CV death",4,"0.7","2.0",4,"0.7","2.0","1.00","0.25","3.99","0.997"),
("All-cause death",22,"3.8","11.2",16,"2.8","8.1","1.37","0.72","2.61","0.34")]
H=[];cpt=[]
for lab,e1,p1,r1,e0,p0,r0,h,l,u,p in T3:
    counts+=[cnt(f"{lab} valsartan",e1,575,p1,"Table 3"),cnt(f"{lab} amlodipine",e0,575,p0,"Table 3")]
    H.append(hr(lab,h,l,u,p,e1,e0,cov=False,src="Table 3 (crude Cox)",n1=575,n0=575))
nest={"Composite":["AMI","Stroke","Coronary revascularisation","HF admission","CV death"],"Stroke":["Ischaemic stroke","ICH","SAH"]}
for a,(i,j) in (("valsartan",(1,3)),("amlodipine",(4,6))):
    cpt.append({"label":f"Table 3 incidence rates, {a}","per":1000,"source":"Table 3","nesting":nest,
                "rows":[{"label":t[0],"events":t[i],"rate":t[j]} for t in T3]})
counts+=[cnt("Completed follow-up",1117,1150,"97","Results"),cnt("Clinical AE patients valsartan",148,575,"26","Results"),
         cnt("Clinical AE patients amlodipine",162,575,"28","Results")]
parts=[{"label":"Stroke subtypes valsartan","overall":{"n":13},"rows":[{"sub":"isch","n":10},{"sub":"ICH","n":2},{"sub":"SAH","n":1}]},
 {"label":"Stroke subtypes amlodipine","overall":{"n":16},"rows":[{"sub":"isch","n":11},{"sub":"ICH","n":4},{"sub":"SAH","n":1}]},
 {"label":"Primary events (text 56 events) = component counts, valsartan","overall":{"n":56},"rows":[{"sub":k,"n":t[1]} for t in T3 for k in [t[0]] if k in nest["Composite"]]},
 {"label":"Primary events (text 64 events) = component counts, amlodipine","overall":{"n":64},"rows":[{"sub":k,"n":t[4]} for t in T3 for k in [t[0]] if k in nest["Composite"]]},
 {"label":"Glucose status valsartan","overall":{"n":575},"rows":[{"sub":"T2DM","n":470},{"sub":"IGT","n":105}]},
 {"label":"Glucose status amlodipine","overall":{"n":575},"rows":[{"sub":"T2DM","n":472},{"sub":"IGT","n":103}]}]
B=[("Women",197,199,"34","34","0.90"),("Current smoker",106,104,"18","18","0.88"),("Dyslipidaemia",245,253,"43","44","0.63"),
("Previous CVD",150,156,"26","27","0.69"),("Previous cerebrovascular",24,30,"4","5","0.40"),("Antihypertensive use",327,327,"57","57","1.00"),
("ARB",171,168,"30","29","0.85"),("ACEI",54,44,"9","8","0.29"),("CCB",258,275,"45","48","0.32"),("Beta-blockers",125,147,"22","26","0.13"),
("Alpha-blockers",12,17,"2","3","0.35"),("Antialdosterone",15,10,"3","2","0.31"),("Thiazides",17,13,"3","2","0.46"),("Other diuretics",20,25,"4","4","0.45"),
("T2DM",470,472,"82","82","0.88"),("Sulfonylurea",141,134,"25","23","0.58"),("Insulin",40,36,"7","6","0.64"),("Other hypoglycaemic",196,198,"34","34","0.80"),
("Aspirin",157,162,"27","28","0.74"),("Statins",227,217,"40","38","0.55")]
C=[("Age","63","8","63","8","0.62"),("BMI","25","4","25","4","0.21"),("SBP","145","18","144","19","0.44"),("DBP","82","13","81","13","0.71"),
("Heart rate","70","11","71","12","0.31"),("HbA1c","7.0","1.4","6.9","1.1","0.08"),("FPG","8.2","3.0","7.9","2.6","0.08"),
("HDL","1.6","0.4","1.6","0.4","0.49"),("LDL","3.6","1.0","3.6","1.0","0.12"),("Uric acid","328","83","334","84","0.28"),
("BUN","5.6","1.5","5.6","1.6","0.79"),("Creatinine","60","18","60","17","0.71")]
V=[];tests=[]
for k,a,b,p,q,pv in B:
    V.append(binv(k,[a,b],[p,q])); tests.append({"label":f"Table 1 {k}","type":"chi2","table":[[a,575-a],[b,575-b]],"p":pv,"source":"Table 1"})
for k,m1,s1,m0,s0,pv in C:
    v=cont(k,(m1,s1),(m0,s0)); v["p"]=pv; V.append(v)
    tests.append({"label":f"Table 1 {k}","type":"t","groups":[{"mean":m1,"sd":s1,"n":575},{"mean":m0,"sd":s0,"n":575}],"p":pv,"source":"Table 1"})
rt=lambda r:{"times":[0,6,12,18,24,30,36,42,48,54],"at_risk":r}
arms=[{"arm":"Valsartan","role":"arm1","n_randomized":575,"events":54,"risk_table":rt([575,562,549,536,492,443,343,253,206,165])},
      {"arm":"Amlodipine","role":"arm0","n_randomized":575,"events":56,"risk_table":rt([575,567,555,540,493,445,336,250,197,159])}]
ext={"paper":{"id":"retracted_nagoya_hypertension2012","citation":"Muramatsu T et al. NAGOYA HEART Study. Hypertension 2012;59:580 (retracted)","set":"retracted"},
 "endpoints":[{"name":"Primary composite","hr_rows":H,"arms":arms}],
 "consistency":{"counts":counts,"partitions":parts,"tests":tests,"common_pt":cpt},
 "baseline":{"arms":["Valsartan","Amlodipine"],"n":[575,575],"variables":V}}
save("retracted_nagoya_hypertension2012",ext)
