import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from helpers import *
T=list(range(0,58,3))
E=[{"name":"RFS by ctDNA status (tissue-free assay)","arms":[
    {"arm":"ctDNA detected","role":"arm1","time_varying_group":True,"risk_table":{"times":T,"at_risk":[21,21,16,24,21,21,15,15,14,10,10,10,7,4,3,2,1,1,1,0]}},
    {"arm":"ctDNA not detected","role":"arm0","n_randomized":159,"time_varying_group":True,"risk_table":{"times":T,"at_risk":[159,132,126,110,104,99,92,88,85,78,69,62,52,39,26,17,7,4,2,0]}}],
   "hr_rows":[hr("RFS ctDNA detected vs not","27.2","13.7","54.2","<0.001",cov=False,src="Fig 1")]},
   {"name":"Lead time","hr_rows":[hr("Tissue-free vs dPCR, RFS from detection","0.57","0.34","0.95","0.03",cov=False,ptest="mixed-effects",src="Fig 3D"),
     hr("Tissue-free vs tumour-informed","1.46","0.87","2.44","0.15",cov=False,src="Fig 5D")]}]
counts=[cnt("ctDNA detected",54,159,"34.0","Abstract"),cnt("Same time point both assays",28,42,"66.7","Results"),cnt("Earlier by tissue-free",14,42,"33.3","Results")]
ext={"paper":{"id":"control_cunningham_jamaoncol2026","citation":"Cunningham N et al. Tissue-free vs tumour-informed ctDNA in early TNBC. JAMA Oncol 2026 (diagnostic cohort)","set":"control"},
 "endpoints":E,"consistency":{"counts":counts,"partitions":[{"label":"Detection timing","overall":{"n":42},"rows":[{"sub":"same","n":28},{"sub":"earlier","n":14}]}]}}
save("control_cunningham_jamaoncol2026",ext)
