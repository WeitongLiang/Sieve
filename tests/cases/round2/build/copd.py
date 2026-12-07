import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
T=[0,30,60,90,120,150,180]
arms=[{"arm":"Intervention","role":"arm1","n_randomized":120,"risk_table":{"times":T,"at_risk":[120,107,90,85,76,74,70]},"landmarks":[{"t":180,"S":"0.58"}],"scale":"proportion","censored_known_min":15},
      {"arm":"Usual care","role":"arm0","n_randomized":120,"risk_table":{"times":T,"at_risk":[119,93,80,66,61,56,54]},"landmarks":[{"t":180,"S":"0.43"}],"scale":"proportion",
       "median":{"value":"126","lo":"81","hi":"180"}}]
E=[{"name":"First COPD acute care event or death","arms":arms,"hr_rows":[hr("Adjusted HR intervention vs usual care","0.67","0.46","0.96","0.03",src="Fig 2")]},
   {"name":"Event rates","hr_rows":[hr("IRR unadjusted","0.51","0.41","0.64","<0.001",cov=False,src="text"),hr("IRR adjusted","0.63","0.53","0.76","<0.001",src="text"),
     hr("OR >=1 event","0.57","0.34","0.97","0.04",cov=False,src="text")]}]
N=120
C=[("White",100,98,"83.3","81.6",120),("African American",18,20,"15.0","16.7",120),("AI/AN",2,2,"1.7","1.7",120),("Male",44,48,"36.7","40.0",120),("Female",76,72,"63.3","60.0",120),
("Education <12",53,44,"44.2","36.6",120),("Income <=20k",76,75,"63.3","62.5",120),("Living alone",23,21,"19.2","17.5",120),("Has helper",77,75,"64.7","62.5",120),
("Hospitalised past year",100,95,"83.3","79.2",120),("Home oxygen",41,58,"34.2","48.3",120),("Smoking",43,49,"35.8","40.8",120)]
M=[("Inhaled steroids",57,56,"52.3","50.9"),("Combined BA+AC",20,29,"18.3","26.4"),("Anticholinergic",13,3,"11.9","2.7"),("SABA",10,14,"9.2","12.7"),("Theophylline",7,7,"6.4","6.4"),("LABA",2,1,"1.8","0.9")]
counts=[]
for k,a,b,p,q,n in C: counts+=[cnt(f"{k} intervention",a,n,p,"Table 1"),cnt(f"{k} usual care",b,n,q,"Table 1")]
for k,a,b,p,q in M: counts+=[cnt(f"{k} intervention (den 109)",a,109,p,"Table 1"),cnt(f"{k} usual care (den 110)",b,110,q,"Table 1")]
counts+=[cnt("LTFU usual care",16,120,"14","text"),cnt("LTFU intervention",15,120,"13","text"),cnt("Deaths intervention",7,120,"5.8","text"),cnt("Deaths usual care",8,120,"6.7","text")]
parts=[{"label":"Race intervention","overall":{"n":120},"rows":[{"sub":"W","n":100},{"sub":"AA","n":18},{"sub":"AI","n":2}]},
 {"label":"Race usual care","overall":{"n":120},"rows":[{"sub":"W","n":98},{"sub":"AA","n":20},{"sub":"AI","n":2}]},
 {"label":"Sex intervention","overall":{"n":120},"rows":[{"sub":"M","n":44},{"sub":"F","n":76}]},{"label":"Sex usual","overall":{"n":120},"rows":[{"sub":"M","n":48},{"sub":"F","n":72}]},
 {"label":"Medicine class intervention (den 109 from pct)","overall":{"n":109},"rows":[{"sub":k,"n":a} for k,a,*_ in M]},
 {"label":"Medicine class usual (den 110 from pct)","overall":{"n":110},"rows":[{"sub":k,"n":b} for k,_,b,*_ in M]},
 {"label":"Acute care events","overall":{"n":237},"rows":[{"sub":"hosp","n":195},{"sub":"ED","n":42}]},
 {"label":"Study total 237 events >= events among 6-month survivors (81 and 157 forced by means 0.72x113 and 1.40x112)","overall":{"n":237},
  "rows":[{"sub":"intervention","n":81},{"sub":"usual care","n":157}],"exhaustive":False}]
co=[{"name":"COPD acute care events per participant","kind":"count","count_type":"event_count","arms":[
     {"arm":"Intervention","n":113,"mean":"0.72","mean_ci":["0.45","0.97"]},{"arm":"Usual care","n":112,"mean":"1.40","mean_ci":["1.01","1.79"]}]}]
ext={"paper":{"id":"retracted_copd_jama2018","citation":"Aboumatar H et al. JAMA 2018;320:2335 (retracted and replaced 2019; original version)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":parts},"count_outcomes":co,
 "baseline":{"arms":["Intervention","Usual care"],"n":[120,120],"variables":[binv(k,[a,b],[p,q]) for k,a,b,p,q,n in C if k not in ("Female",)]+
   [cont("Age",("66.0","10.0"),("63.9","9.6")),cont("FEV1 %pred",("35.8","14.2"),("33.3","16.0")),cont("FEV1/FVC",("57.4","15.7"),("56.1","17.4"))]}}
save("retracted_copd_jama2018",ext)
