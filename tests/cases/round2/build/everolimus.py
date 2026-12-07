import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
E=[{"name":"PFS/OS","hr_rows":[hr("PFS everolimus vs placebo","0.27","0.13","0.59","<0.001",cov=False,ptest="log-rank",src="Results"),
   hr("OS everolimus vs placebo","0.92","0.31","2.67","0.55",cov=False,ptest="log-rank",src="Results")]}]
T1=[("Male",23,19,"52","54"),("Female",21,16,"48","56"),("WHO 0",29,22,"66","63"),("WHO 1",12,10,"27","29"),("WHO 2",3,3,"7","9"),
("Well diff",32,27,"73","77"),("Moderate diff",10,7,"23","20"),("Grade unknown",2,1,"4","3"),("Chemotherapy",37,28,"82","80"),("Radiotherapy",7,7,"18","20"),
("SSA",15,10,"34","29"),("Dx <=6mo",15,11,"34","31"),("Dx 6mo-2y",10,9,"23","26"),("Dx 2-5y",11,8,"25","23"),("Dx >5y",8,7,"18","20"),
("Prog <=1mo",25,20,"57","57"),("Prog 1-3mo",12,9,"27","26"),("Prog 3-12mo",6,6,"14","17"),("Prog >12mo",1,0,"2","0"),
("Liver",40,32,"91","91"),("Pancreas",25,22,"57","63"),("Lymph nodes",13,11,"30","33"),("Bone",20,15,"45","43"),("Lung",12,9,"27","26")]
T2=[("Continuous",25,11,"57","31"),("Discontinued",19,24,"43","69"),("Disc PD",10,22,"23","63"),("G3/4 AE",35,7,"80","20"),("Death",1,1,"2","3")]
T3=[("PR",2,1,"5","3"),("SD",38,9,"86","26"),("PD",3,25,"7","71"),("Unknown",1,0,"2","0")]
T4=[("All AE",42,35,29,7,"95","80","83","20"),("Rash",38,0,7,0,"86","0","20","0"),("Stomatitis",30,11,3,0,"68","25","9","0"),("Infections",33,10,16,4,"75","22","46","11"),
("Nail",18,0,0,0,"41","0","0","0"),("Epistaxis",32,1,0,0,"73","2","0","0"),("Pneumonitis",27,4,0,0,"61","9","0","0"),("Dysgeusia",19,1,5,0,"43","2","14","0"),
("Fatigue",10,0,3,0,"23","0","9","0"),("Anaemia",22,5,2,0,"50","11","6","0"),("Glossitis",15,2,0,0,"34","5","0","0"),("Headache",19,2,7,0,"43","5","20","0")]
counts=[]
for k,a,b,p,q in T1+T2+T3: counts+=[cnt(f"{k} everolimus",a,44,p),cnt(f"{k} placebo",b,35,q)]
for k,a,g,b,h,p,pg,q,qh in T4: counts+=[cnt(f"AE {k} all everolimus",a,44,p,"Table 4"),cnt(f"AE {k} G3/4 everolimus",g,44,pg,"Table 4"),cnt(f"AE {k} all placebo",b,35,q,"Table 4"),cnt(f"AE {k} G3/4 placebo",h,35,qh,"Table 4")]
counts+=[cnt("Neutropenia G3/4 everolimus (text)",5,44,"14","text"),cnt("Anaemia G3/4 everolimus (text)",5,44,"14","text")]
parts=[]
for grp in [("Sex",["Male","Female"]),("WHO",["WHO 0","WHO 1","WHO 2"]),("Grade",["Well diff","Moderate diff","Grade unknown"]),("Time from dx",["Dx <=6mo","Dx 6mo-2y","Dx 2-5y","Dx >5y"]),
            ("Time from progression",["Prog <=1mo","Prog 1-3mo","Prog 3-12mo","Prog >12mo"]),("Disposition",["Continuous","Discontinued"]),("Response",["PR","SD","PD","Unknown"])]:
    rows={r[0]:r for r in T1+T2+T3}
    for j,(arm,n) in enumerate([("everolimus",44),("placebo",35)]):
        parts.append({"label":f"{grp[0]} {arm}","overall":{"n":n},"rows":[{"sub":k,"n":rows[k][1+j]} for k in grp[1]]})
cross=[{"label":"G3/4 anaemia everolimus: Table 4 vs text","values":{"Table 4":"5 (11%)","text":"5 (14%)"}}]
ext={"paper":{"id":"retracted_everolimus_medoncol2014","citation":"Yao J et al. Med Oncol 2014;31:251 (retracted)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":parts,"cross_refs":cross},
 "baseline":{"arms":["Everolimus","Placebo"],"n":[44,35],"variables":[binv(k,[a,b],[p,q]) for k,a,b,p,q in T1 if k not in ("Female",)]}}
save("retracted_everolimus_medoncol2014",ext)
