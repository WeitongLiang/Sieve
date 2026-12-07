import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from helpers import *
SRC="Table 1"
# Table 1: name: (women overall, women val, women non, men overall, men val, men non) as (mean,sd)
T1={"Age":[(67,8),(67,8),(67,9),(64,10),(64,10),(64,10)],
"SBP":[(140,11),(141,11),(140,11),(139,11),(139,11),(139,10)],
"DBP":[(80,10),(81,10),(80,10),(82,11),(82,10),(82,11)],
"Heart rate":[(72,10),(72,10),(72,9),(71,11),(71,11),(71,11)],
"BMI":[(24,4),(24,4),(24,4),(24,3),(24,3),(24,3)],
"CTR":[(52,5),(52,5),(52,5),(50,5),(50,5),(50,5)],
"ECG SV1+RV5":[(28,10),(29,10),(27,10),(30,10),(30,11),(30,11)],
"EF":[(64,10),(64,10),(64,10),(60,11),(60,11),(60,11)],
"FS":[(40,8),(40,8),(40,8),(37,8),(37,8),(36,8)],
"LVMI":[(134,41),(135,42),(133,39),(141,41),(140,39),(142,42)],
"TC mg/dl":[(216,34),(217,35),(216,34),(201,33),(201,32),(201,33)],
"LDL mg/dl":[(129,31),(130,32),(128,31),(118,30),(118,30),(118,30)],
"HDL mg/dl":[(59,15),(59,15),(59,16),(52,14),(52,14),(53,14)],
"TG mg/dl":[(141,79),(140,73),(142,86),(153,87),(157,89),(150,85)],
"HbA1c":[("5.6","1.0"),("5.5","0.9"),("5.6","1.0"),("5.6","1.0"),("5.7","1.0"),("5.6","0.9")],
"FPG mg/dl":[(113,34),(110,30),(114,37),(120,38),(119,37),(120,39)],
"Creatinine mg/dl":[("0.7","0.2"),("0.7","0.2"),("0.7","0.2"),("0.9","0.2"),("0.9","0.2"),("0.9","0.2")],
"Sodium":[(142,3),(142,2),(142,3),(141,3),(141,3),(141,2)],
"Potassium":[("4.2","1.1"),("4.1","0.4"),("4.2","1.4"),("4.2","0.4"),("4.2","0.4"),("4.2","0.4")]}
CAT={"Current smoker":[53,23,30,468,236,232],"Diabetes":[172,78,94,457,237,220],"Hyperlipidaemia":[596,295,301,1029,517,512],
"CHD":[236,117,119,800,397,403],"Heart failure":[105,53,52,245,123,122],"Atrial fibrillation":[57,33,24,160,82,78]}
CATP={"Current smoker":["5","4","6","23","23","23"],"Diabetes":["16","15","18","22","23","22"],"Hyperlipidaemia":["57","57","58","50","51","50"],
"CHD":["23","22","23","39","39","40"],"Heart failure":["10","10","10","12","12","12"],"Atrial fibrillation":["5","6","5","8","8","8"]}
MED={"CCB":([743,374,369,1309,667,642],"72 72 71 64 65 63"),"ACEI":([338,177,161,735,371,364],"33 34 31 36 36 36"),
"Beta-blocker":([300,156,144,688,330,358],"29 30 28 34 32 35"),"Alpha-blocker":([57,26,31,110,48,62],"5 5 6 5 5 6"),
"Thiazide":([31,13,18,37,16,21],"3 2 3 2 2 2"),"Other diuretics":([89,41,48,154,76,78],"9 8 9 8 7 8"),
"Antialdosterone":([40,16,24,76,36,40],"4 3 5 4 4 4"),"Antiarrhythmic":([50,32,18,108,48,60],"5 6 3 5 5 6"),
"Nicorandil":([48,22,26,137,71,66],"5 4 5 7 7 6"),"Anticoagulant":([29,13,16,93,42,51],"3 2 3 5 4 5"),
"Antiplatelet":([157,72,85,690,348,342],"15 14 16 34 34 33"),"Nitrate":([139,64,75,451,246,205],"13 12 15 22 24 20"),
"Inotropic":([6,2,4,11,6,5],"0.6 0.4 0.8 0.5 0.6 0.5"),"Digoxin":([36,20,16,90,51,39],"3 4 3 4 5 4"),
"Statin":([372,180,192,579,281,298],"36 35 37 28 28 29"),"Fibrate":([18,7,11,61,35,26],"2 1.3 2 3 3 3"),
"Other lipid":([21,12,9,59,34,25],"2 2 2 3 3 2"),"SU":([67,31,36,140,81,59],"6 6 7 7 8 6"),
"Other hypoglycaemic":([44,21,23,80,43,37],"4 4 4 4 4 4"),"Insulin":([9,4,5,37,19,18],"0.9 0.8 1.0 2 2 2")}
T3={"Primary":([65,25,40,176,67,109],"6.3 4.8 7.7 8.6 6.6 11"),"Stroke":([25,12,13,52,17,35],"2.4 2.3 2.5 2.5 1.7 3.4"),
"AMI":([9,2,7,27,15,12],"0.9 0.4 1.4 1.3 1.5 1.2"),"Angina":([19,5,14,53,14,39],"1.8 1.0 2.7 2.6 1.4 3.8"),
"CHF":([18,5,13,37,14,23],"1.7 1.0 2.5 1.8 1.4 2.2"),"Aortic dissection":([1,0,1,11,2,9],"0.1 0.0 0.2 0.5 0.2 0.9"),
"Limb/dialysis/creatinine":([3,2,1,12,5,7],"0.3 0.4 0.2 0.6 0.5 0.7"),"All-cause death":([10,5,5,45,23,22],"1.0 1.0 1.0 2.2 2.3 2.2"),
"CV death":([2,1,1,16,8,8],"0.2 0.2 0.2 0.8 0.8 0.8")}
N=[1038,521,517,2043,1020,1023]; COL=["women overall","women valsartan","women non-ARB","men overall","men valsartan","men non-ARB"]
counts=[];parts=[]
for tab,src in [(CAT,"Table 1"),(MED,"Table 2"),(T3,"Table 3")]:
    for k,v in tab.items():
        c,p=(v if tab is not CAT else (v,CATP[k]))
        p=p.split() if isinstance(p,str) else p
        for i in range(6): counts.append(cnt(f"{k} {COL[i]}",c[i],N[i],p[i],src))
        parts.append({"label":f"{k} women overall = arms","overall":{"n":c[0]},"rows":[{"sub":"val","n":c[1]},{"sub":"non","n":c[2]}],"source":src})
        parts.append({"label":f"{k} men overall = arms","overall":{"n":c[3]},"rows":[{"sub":"val","n":c[4]},{"sub":"non","n":c[5]}],"source":src})
counts.append(cnt("Women aged >=55 share of women (Fig 4 N vs text '67%')",478+476,1038,"67","Fig 4 N; Results text"))
counts += [cnt("Fig 4 valsartan women>=55 primary",23,478,"4.8","Fig 4"),cnt("Fig 4 non-ARB women>=55 primary",38,476,"8.0","Fig 4")]
# partitions to the main Jikei paper (Lancet 2007)
MAIN={"Primary":(92,149),"Stroke":(29,48),"AMI":(17,19),"Angina":(19,53),"CHF":(19,36),"Aortic dissection":(2,10),
"Current smoker":(259,262),"CHD":(514,522),"Heart failure":(176,174),"Hyperlipidaemia":(812,813),"Diabetes":(315,314),"CCB":(1041,1011)}
for k,(a,b) in MAIN.items():
    v=(T3.get(k) or MED.get(k) or (CAT.get(k),None))[0]
    parts.append({"label":f"{k} valsartan: Lancet 2007 = women + men (this paper)","overall":{"n":a},"rows":[{"sub":"women","n":v[1]},{"sub":"men","n":v[4]}],"source":"cross-paper"})
    parts.append({"label":f"{k} non-ARB: Lancet 2007 = women + men (this paper)","overall":{"n":b},"rows":[{"sub":"women","n":v[2]},{"sub":"men","n":v[5]}],"source":"cross-paper"})
pooled=[]
for k,v in T1.items():
    for s,o in [("women",0),("men",3)]:
        pooled.append({"label":f"{k} {s}: overall vs arms","components":[{"n":N[o+1],"mean":str(v[o+1][0]),"sd":str(v[o+1][1])},{"n":N[o+2],"mean":str(v[o+2][0]),"sd":str(v[o+2][1])}],
                       "overall":{"mean":str(v[o][0]),"sd":str(v[o][1])},"source":"Table 1","union_stated":True})
MAINC={"Age":(("65","10"),("65","10")),"SBP":(("139.2","11.4"),("138.8","10.6")),"DBP":(("81.4","10.5"),("81.4","10.8")),
"Heart rate":(("71","11"),("72","11")),"BMI":(("24","3"),("24","3")),"ECG SV1+RV5":(("29","11"),("28","11")),
"HbA1c":(("5.6","1.0"),("5.6","1.0")),"Potassium":(("4.2","0.4"),("4.2","0.9"))}
for k,(mv,mn) in MAINC.items():
    v=T1[k]
    for arm,m,(i,j) in [("valsartan",mv,(1,4)),("non-ARB",mn,(2,5))]:
        pooled.append({"label":f"{k} {arm}: Lancet 2007 Table 1 vs women+men (this paper)","components":[{"n":N[i],"mean":str(v[i][0]),"sd":str(v[i][1])},{"n":N[j],"mean":str(v[j][0]),"sd":str(v[j][1])}],
                       "overall":{"mean":m[0],"sd":m[1]},"source":"cross-paper","union_stated":False})
def bl(o,label,n):
    vs=[cont(k,(str(v[o+1][0]),str(v[o+1][1])),(str(v[o+2][0]),str(v[o+2][1]))) for k,v in T1.items()]
    vs+=[binv(k,[c[o+1],c[o+2]],[CATP[k][o+1],CATP[k][o+2]]) for k,c in CAT.items()]
    vs+=[binv(k,[c[o+1],c[o+2]],p.split()[o+1:o+3],"Table 2") for k,(c,p) in MED.items()]
    return {"label":label,"arms":["Valsartan","Non-ARB"],"n":n,"variables":vs}
H=[hr("Primary, women",'0.64','0.39','1.06','0.075',25,40,src="Text/Fig 3",n1=521,n0=517),
   hr("Primary, men",'0.61','0.44','0.82','0.001',67,109,src="Text/Fig 3",n1=1020,n0=1023),
   hr("Primary, men vs women",'1.374','1.022','1.847',None,176,65,src="Fig 2 legend",n1=2043,n0=1038),
   hr("Primary, men vs women (Fig 2 label)",'1.37','1.02','1.85','0.035',176,65,src="Fig 2",n1=2043,n0=1038),
   hr("Stroke, men",'0.49','0.27','0.89',None,17,35,src="Text",n1=1020,n0=1023),
   hr("Angina, men",'0.36','0.20','0.66',None,14,39,src="Text",n1=1020,n0=1023),
   hr("Angina, women",'0.35','0.13','0.98',None,5,14,src="Text",n1=521,n0=517),
   hr("Primary, women >=55",'0.60','0.36','0.99',None,23,38,src="Fig 4",n1=478,n0=476)]
ext={"paper":{"id":"retracted_jikei_sex_jhh2010","citation":"Yoshida H et al. J Hypertens 2010;28:1150 (retracted)","set":"retracted"},
 "endpoints":[{"name":"Primary endpoint by sex","hr_rows":H}],
 "consistency":{"counts":counts,"partitions":parts,"pooled_moments":pooled},
 "baselines":[bl(0,"Women",[521,517]),bl(3,"Men",[1020,1023])]}
save("retracted_jikei_sex_jhh2010",ext)
print(len(counts),len(parts),len(pooled))
