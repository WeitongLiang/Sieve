import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
H=[("Recovery, overall","1.32","1.06","1.65",".02"),("Recovery, severe nonchronic","2.21","1.48","3.31",".001"),("Attrition","0.70","0.47","1.04",".08"),
("Recovery, Axis II","1.46","1.16","1.84",".001"),("Recovery, low severity","1.13","0.83","1.55",".44"),("Recovery, high severity","1.61","1.18","2.20",".003"),
("Recovery, nonchronic","1.64","1.23","2.20",".001"),("Recovery, chronic","0.83","0.58","1.20",".33")]
rows=[hr(l,h,lo,hi,p,cov=False,ptest="Wald (subdistribution hazard, t)",src="Results") for l,h,lo,hi,p in H]
nnt=[{"label":"Recovery overall","p1":"75.2","p0":"65.6","nnt":"11"},{"label":"Severe nonchronic","p1":"84.7","p0":"57.7","nnt":"4"},
 {"label":"Low severity","p1":"74.2","p0":"70.1","nnt":"28"},{"label":"High severity","p1":"76.9","p0":"60.3","nnt":"6"},
 {"label":"Nonchronic","p1":"79.5","p0":"62.8","nnt":"6"},{"label":"Chronic","p1":"65.8","p0":"72.1","nnt":"-17"}]
counts=[cnt("Terminated ADM+CT",16,227,"7.0"),cnt("Terminated ADM",21,225,"9.3"),cnt("Did not complete",97,452,"21.5")]
parts=[{"label":"Non-completion","overall":{"n":97},"rows":[{"sub":"dropout","n":91},{"sub":"withdrawn","n":6}]},
 {"label":"Non-completion by phase","overall":{"n":97},"rows":[{"sub":"acute","n":68},{"sub":"continuation","n":29}]},
 {"label":"Withdrawn reasons","overall":{"n":6},"rows":[{"sub":"substance","n":4},{"sub":"manic","n":2}]},
 {"label":"Terminations","overall":{"n":37},"rows":[{"sub":"no remission","n":29},{"sub":"no recovery","n":8}]},
 {"label":"Terminations by arm","overall":{"n":37},"rows":[{"sub":"ADM+CT","n":16},{"sub":"ADM","n":21}]}]
ext={"paper":{"id":"retracted_hollon_jamapsych2014","citation":"Hollon SD et al. JAMA Psychiatry 2014;71:1157 (retracted and replaced 2016; this is the replacement)","set":"retracted"},
 "endpoints":[{"name":"Recovery (subdistribution hazards)","hr_rows":rows}],"consistency":{"counts":counts,"partitions":parts,"nnt":nnt}}
save("retracted_hollon_jamapsych2014",ext)
