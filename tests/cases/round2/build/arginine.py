import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
E=[{"name":"OS","hr_rows":[hr("OS arginine vs control (deaths as printed: 17/37 vs 6/36)","0.53","0.30","0.93","0.03",17,6,cov=False,ptest="log-rank",src="Results",n1=37,n0=36)]},
   {"name":"Other","hr_rows":[hr("PFS arginine vs control","0.54","0.33","0.90","0.02",cov=False,ptest="log-rank",src="Results"),
     hr("Gender (Table 4)","0.71","0.32","1.15","0.33",src="Table 4"),hr("Age (Table 4)","0.94","0.87","1.09","0.46",src="Table 4"),hr("ECOG >=2 (Table 4)","1.47","1.10","1.98","0.02",src="Table 4")]}]
counts=[cnt("Male arg",21,37,"56.8"),cnt("Male ctl",19,36,"52.8"),cnt("Female arg",16,37,"43.2"),cnt("Female ctl",17,36,"47.2"),
 cnt("ECOG0 arg",19,37,"51.4"),cnt("ECOG0 ctl",18,36,"50.0"),cnt("ECOG1 arg",8,37,"21.6"),cnt("ECOG1 ctl",11,36,"30.6"),cnt("ECOG2 arg",10,37,"27.0"),cnt("ECOG2 ctl",7,36,"19.4"),
 cnt("Radical arg",32,37,"86.5"),cnt("Radical ctl",28,36,"77.8"),cnt("Palliative arg",5,37,"13.5"),cnt("Palliative ctl",8,36,"22.2")]
tests=[{"label":"Table 1 sex","type":"chi2","table":[[21,16],[19,17]],"p":"0.82"},{"label":"Table 1 operation","type":"chi2","table":[[32,5],[28,8]],"p":"0.95"},
 {"label":"Table 1 ECOG","type":"chi2","table":[[19,8,10],[18,11,7]],"p":"0.60"},
 {"label":"Table 1 weight loss","type":"t","groups":[{"mean":"13.6","sd":"6.2","n":37},{"mean":"13.2","sd":"5.8","n":36}],"p":"0.76"}]
V=[binv("Male",[21,19],["56.8","52.8"]),{"name":"ECOG","type":"categorical","levels":[{"level":"0","counts":[19,18]},{"level":"1","counts":[8,11]},{"level":">=2","counts":[10,7]}]},
   binv("Radical",[32,28],["86.5","77.8"]),cont("Weight loss",("13.6","6.2"),("13.2","5.8"))]
ext={"paper":{"id":"retracted_arginine_jcrco2013","citation":"Zhao H et al. J Cancer Res Clin Oncol 2013;139:1465 (retracted)","set":"retracted"},
 "endpoints":E,"consistency":{"counts":counts,"tests":tests},"baseline":{"arms":["Arginine","Control"],"n":[37,36],"variables":V}}
save("retracted_arginine_jcrco2013",ext)
