import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
H=[hr("Time to first AECOPD (abstract)","0.73","0.63","0.84","<0.001",src="Abstract"),
   hr("First hospitalisation any cause","0.94","0.76","1.15","0.52",src="Table 2"),hr("First COPD hospitalisation","0.82","0.64","1.07","0.15",src="Table 2"),
   hr("First ED/urgent visit","0.81","0.63","1.04","0.09",src="Table 2"),hr("First unscheduled office visit","0.85","0.74","0.98","0.02",src="Table 2"),
   hr("First intubation","0.79","0.04","1.75","0.56",src="Table 2")]
rates=[{"label":f"{k} rate within own CI","rate":r,"lo":l,"hi":h} for k,r,l,h in [("Office visit azithro","2.46","2.08","2.48"),("Office visit placebo","2.57","2.21","2.60")]]
ext={"paper":{"id":"control_azithro_nejm2011","citation":"Albert RK et al. Azithromycin for prevention of COPD exacerbations. NEJM 2011;365:689","set":"control"},
 "endpoints":[{"name":"Time-to-first-event","hr_rows":H}],"consistency":{"counts":[cnt("Hearing decrement azithro (n unknown)",0,1,None)][:0]}}
save("control_azithro_nejm2011",ext)
