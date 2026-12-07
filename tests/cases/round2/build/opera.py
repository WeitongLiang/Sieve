import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
T=list(range(0,97,12))
def ep(name,ev1,ev0,F1,F0,r1,r0,h,lo,hi,p):
    return {"name":name,"arms":[
      {"arm":"Ocrelizumab","role":"arm1","n_randomized":827,"events":ev1,"risk_table":{"times":T,"at_risk":r1},"scale":"percent","landmarks":[{"t":96,"F":F1}]},
      {"arm":"Interferon beta-1a","role":"arm0","n_randomized":829,"events":ev0,"risk_table":{"times":T,"at_risk":r0},"scale":"percent","landmarks":[{"t":96,"F":F0}]}],
      "hr_rows":[hr(name+" (pooled)",h,lo,hi,p,ev1,ev0,src="Fig 2/Abstract",n1=827,n0=829)]}
E=[ep("CDP 12 wk",75,113,"9.8","15.2",[827,795,765,737,716,702,688,672,526],[829,784,741,696,665,632,608,583,449],"0.60","0.45","0.81","<0.001"),
   ep("CDP 24 wk",57,87,"7.6","12.0",[827,797,772,748,731,717,704,688,540],[829,785,747,705,677,644,622,600,466],"0.60","0.43","0.84","0.003")]
counts=[cnt("CDP12 ocrelizumab",75,827,"9.1","Abstract"),cnt("CDP12 IFN",113,829,"13.6","Abstract"),cnt("CDP24 ocrelizumab",57,827,"6.9","Abstract"),cnt("CDP24 IFN",87,829,"10.5","Abstract")]
ext={"paper":{"id":"control_opera_nejm2017","citation":"Hauser SL et al. OPERA I/II. NEJM 2017;376:221","set":"control"},
 "endpoints":E,"consistency":{"counts":counts}}
save("control_opera_nejm2017",ext)
