import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
OSF=[("PD-L1","IC1/TC1",59,60,56,56,"0.74","0.51","1.07"),("PD-L1","IC2/TC2",19,20,23,23,"0.56","0.30","1.04"),("PD-L1","IC3/TC3",5,5,6,6,"0.62","0.19","2.04"),
("Sex","Female",32,32,33,33,"0.86","0.52","1.40"),("Sex","Male",51,53,52,52,"0.62","0.42","0.92"),("Age","<65",40,41,39,39,"0.53","0.34","0.84"),("Age",">=65",43,44,46,46,"0.89","0.58","1.35"),
("ECOG","0",49,51,53,53,"0.50","0.33","0.74"),("ECOG","1",34,34,32,32,"1.19","0.73","1.93"),("CA19-9","<200",37,38,36,36,"0.78","0.49","1.24"),("CA19-9",">=200",46,47,49,49,"0.63","0.42","0.95"),
("CA19-9 response","Responder",32,33,24,24,"0.71","0.42","1.21"),("CA19-9 response","<74 throughout",33,34,27,27,"0.84","0.50","1.40"),("CA19-9 response","Non-responder",18,18,34,34,"0.74","0.42","1.32")]
PFSF=[("PD-L1","IC1/TC1",60,60,56,56,"0.61","0.42","0.88"),("PD-L1","IC2/TC2",20,20,23,23,"0.51","0.27","0.93"),("PD-L1","IC3/TC3",5,5,6,6,"0.56","0.17","1.85"),
("Sex","Female",32,32,33,33,"0.76","0.47","1.24"),("Sex","Male",53,53,52,52,"0.52","0.35","0.77"),("Age","<65",41,41,39,39,"0.48","0.31","0.75"),("Age",">=65",44,44,46,46,"0.73","0.48","1.11"),
("ECOG","0",51,51,53,53,"0.47","0.31","0.70"),("ECOG","1",34,34,32,32,"0.87","0.54","1.42"),("CA19-9","<200",38,38,36,36,"0.69","0.44","1.10"),("CA19-9",">=200",47,47,49,49,"0.52","0.35","0.79"),
("CA19-9 response","Responder",33,33,24,24,"0.56","0.33","0.95"),("CA19-9 response","<74 throughout",34,34,27,27,"0.73","0.43","1.22"),("CA19-9 response","Non-responder",18,18,34,34,"0.71","0.40","1.27")]
def rows(ep,F,ov):
    h,l,u,p,d1,d0=ov
    out=[hr(f"{ep} / Overall",h,l,u,p,d1,d0,cov=False,src="Fig 2/text",n1=85,n0=85)]
    out[0]["p_sided"]=1
    for p,s,d1,n1,d0,n0,h,l,u in F:
        r=hr(f"{ep} / {p} / {s}",h,l,u,None,d1,d0,cov=False,src="Fig 3",n1=n1,n0=n0); r.update(partition=p,subgroup=s); out.append(r)
    return out
def parts(ep,F,D1,D0):
    out=[]
    for p in dict.fromkeys(x[0] for x in F):
        rs=[x for x in F if x[0]==p]
        out.append({"label":f"{ep} forest {p}, pembro arm","overall":{"events":D1,"n":85},"rows":[{"sub":x[1],"events":x[2],"n":x[3]} for x in rs]})
        out.append({"label":f"{ep} forest {p}, gemcitabine arm","overall":{"events":D0,"n":85},"rows":[{"sub":x[1],"events":x[4],"n":x[5]} for x in rs]})
    return out
E=[{"name":"OS","hr_rows":rows("OS",OSF,("0.69","0.51","0.95","0.021",83,85)),"arms":[
   {"arm":"SBRT+pembro+trametinib","role":"arm1","n_randomized":85,"events":83,"estimator":"km","scale":"percent",
    "risk_table":{"times":[0,5,10,15,20,25],"at_risk":[85,82,60,41,7,2],"censored":[0,0,0,0,0,2]},
    "median":{"value":"14.9","lo":"12.7","hi":"17.1"},"landmarks":[{"t":12,"S":"62.4","lo":"57.1","hi":"67.7"},{"t":24,"S":"1.5","lo":"0.1","hi":"2.9"}]},
   {"arm":"SBRT+gemcitabine","role":"arm0","n_randomized":85,"events":85,"estimator":"km","scale":"percent",
    "risk_table":{"times":[0,5,10,15,20,25],"at_risk":[85,83,57,29,1,0],"censored":[0,0,0,0,0,0]},
    "median":{"value":"12.8","lo":"11.2","hi":"14.4"},"landmarks":[{"t":12,"S":"56.5","lo":"51.1","hi":"61.9"},{"t":24,"S":"0"}]}]},
   {"name":"PFS","hr_rows":rows("PFS",PFSF,("0.60","0.44","0.81","0.0009",85,85)),"arms":[
   {"arm":"SBRT+pembro+trametinib","role":"arm1","n_randomized":85,"events":85,"estimator":"km","scale":"percent",
    "risk_table":{"times":[0,5,10,15,20],"at_risk":[85,56,34,4,0],"censored":[0,0,0,0,0]},
    "median":{"value":"8.2","lo":"6.9","hi":"9.5"},"landmarks":[{"t":12,"S":"21.2","lo":"17.8","hi":"25.6"}]},
   {"arm":"SBRT+gemcitabine","role":"arm0","n_randomized":85,"events":85,"estimator":"km","scale":"percent",
    "risk_table":{"times":[0,5,10,15],"at_risk":[85,44,15,0],"censored":[0,0,0,0]},
    "median":{"value":"5.4","lo":"3.2","hi":"7.6"},"landmarks":[{"t":12,"S":"8.2","lo":"5.2","hi":"11.2"}]}]}]
counts=[cnt("AE any pembro",70,85,"82"),cnt("AE any gem",61,85,"72"),cnt("Haem AE pembro",15,85,"18"),cnt("Haem AE gem",27,85,"32"),
 cnt("G3-4 pembro",26,85,"31"),cnt("G3-4 gem",17,85,"20"),cnt("ALT/AST G3-4 pembro",10,85,"12"),cnt("ALT/AST G3-4 gem",6,85,"7"),
 cnt("Bilirubin pembro",4,85,"5"),cnt("Neutropenia pembro",1,85,"1"),cnt("Neutropenia gem",9,85,"11"),cnt("Thrombocytopenia gem",4,85,"5"),
 cnt("SAE pembro",19,85,"22"),cnt("Disc PD pembro",83,85,"98"),cnt("Disc AE pembro",2,85,"2"),cnt("Disc AE gem",1,85,"1"),cnt("Disc PD gem",41,85,"48"),
 cnt("Completed 8 cycles gem",43,85,"51"),cnt("Dose mod pembro",11,85,"13"),cnt("Dose mod gem",9,85,"11"),cnt("Alive pembro",2,85,"2")]
for p,s,d1,n1,d0,n0,*_ in OSF: counts+=[cnt(f"OS {p} {s} pembro",d1,n1,str(round(100*d1/n1)) if False else None)] if False else []
pcts_os=[("IC1/TC1","98","100"),("IC2/TC2","95","100"),("Male","96","100"),("<65","98","100"),(">=65","98","100"),("0","96","100"),("<200","97","100"),(">=200","98","100"),("Responder","97","100"),("<74 throughout","97","100")]
for s,a,b in pcts_os:
    x=[r for r in OSF if r[1]==s][0]; counts+=[cnt(f"OS forest {s} pembro",x[2],x[3],a,"Fig 3A"),cnt(f"OS forest {s} gem",x[4],x[5],b,"Fig 3A")]
counts.append(cnt("OS overall pembro",83,85,"98","Fig 3A"))
parts_=parts("OS",OSF,83,85)+parts("PFS",PFSF,85,85)+[{"label":"Discontinuation gem","overall":{"n":85},"rows":[{"sub":"AE","n":1},{"sub":"PD","n":41},{"sub":"completed","n":43}]},
 {"label":"Discontinuation pembro","overall":{"n":85},"rows":[{"sub":"PD","n":83},{"sub":"AE","n":2}]}]
ext={"paper":{"id":"retracted_sbrt_lancetoncol2021","citation":"Zhu X et al. Lancet Oncol 2021;22:1093 (retracted and replaced; this is the replacement)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":parts_}}
save("retracted_sbrt_lancetoncol2021",ext)
