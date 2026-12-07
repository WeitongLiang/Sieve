import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
T=[0,12,24,36,48,60,72]
def arms(r1,r0,n1,n0,lm1=None,lm0=None):
    a=[{"arm":"High-dose","role":"arm1","n_randomized":n1,"risk_table":{"times":T,"at_risk":r1},"scale":"percent"},
       {"arm":"Conventional","role":"arm0","n_randomized":n0,"risk_table":{"times":T,"at_risk":r0},"scale":"percent"}]
    if lm1: a[0]["landmarks"]=[lm1]; a[1]["landmarks"]=[lm0]
    return a
E=[{"name":"RFS all","contains":"OS all","arms":arms([442,413,355,271,198,129,80],[443,399,343,247,176,101,58],442,443,{"t":60,"S":"65","lo":"60","hi":"70"},{"t":60,"S":"59","lo":"54","hi":"64"}),
    "hr_rows":[dict(hr("RFS high-dose vs conventional","0.83","0.66","1.03","0.09",cov=False,ptest="log-rank",src="Abstract",n1=442,n0=443),events_total=319)]},
   {"name":"OS all","arms":arms([442,426,387,314,226,146,88],[443,424,391,304,214,123,73],442,443),"hr_rows":[]},
   {"name":"RFS 4-9 nodes","arms":arms([284,269,237,184,138,86,52],[284,264,236,176,125,71,40],284,284),"hr_rows":[]},
   {"name":"RFS >=10 nodes","arms":arms([158,144,118,87,60,43,28],[159,135,107,71,51,30,18],158,159,{"t":60,"S":"61"},{"t":60,"S":"51"}),
    "hr_rows":[hr("RFS >=10 nodes","0.71","0.50","1.00","0.05",cov=False,ptest="log-rank",src="Abstract")]},
   {"name":"RFS HER2-negative","contains":"OS HER2-negative","arms":arms([315,298,264,209,161,106,68],[305,279,245,179,125,73,46],315,305),"hr_rows":[]},
   {"name":"OS HER2-negative","arms":arms([315,306,286,236,180,118,76],[305,293,275,222,154,92,58],315,305),"hr_rows":[]},
   {"name":"RFS HER2-positive","arms":arms([85,77,62,41,23,15,6],[96,83,69,49,39,23,10],85,96),"hr_rows":[]}]
parts=[]
r=[[442,413,355,271,198,129,80],[443,399,343,247,176,101,58]]; a=[[284,269,237,184,138,86,52],[284,264,236,176,125,71,40]]; b=[[158,144,118,87,60,43,28],[159,135,107,71,51,30,18]]
for j,arm in enumerate(["high-dose","conventional"]):
    for k,t in enumerate(T):
        parts.append({"label":f"RFS at risk t={t} {arm}: all = 4-9 + >=10 nodes","overall":{"n":r[j][k]},"rows":[{"sub":"4-9","n":a[j][k]},{"sub":">=10","n":b[j][k]}]})
ext={"paper":{"id":"control_rodenhuis_nejm2003","citation":"Rodenhuis S et al. High-dose chemotherapy with hematopoietic stem-cell rescue for high-risk breast cancer. NEJM 2003;349:7","set":"control"},
 "endpoints":E,"consistency":{"counts":[cnt("RFS events",319,885,"36","text")],"partitions":parts}}
save("control_rodenhuis_nejm2003",ext)
