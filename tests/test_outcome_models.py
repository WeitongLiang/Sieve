"""Small enumeration checks and examples cited in the report."""
import sys, json, unittest
from itertools import product, combinations
from pathlib import Path
from collections import Counter
from math import comb
from fractions import Fraction

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'scripts'))
import outcome_models as model
import consistency_check as consistency
import count_outcome_check as counts
import run_audit


class Outcomes(unittest.TestCase):
    def test_reported_baseline_p(self):
        v = dict(name="Infarction", type="categorical", printed_p=".76",
                 levels=[dict(level="Yes",counts=[30,27])])
        baseline = dict(n=[41,41], variables=[v])
        def check(**extra):
            fs,g = run_audit.evaluate(dict(baseline=baseline, **extra))
            return [f.status for f in fs if f.check=="A.cons.test_p"]
        self.assertEqual(check(),["not_applicable"])
        baseline["p_tests"] = {"categorical":"chi2"}
        self.assertEqual(check(),["infeasible"])
        explicit = dict(label="Infarction", type="chi2", table=[[30,11],[27,14]], p=".76")
        self.assertEqual(check(consistency=dict(tests=[explicit])),["infeasible"])
        v["printed_p"]=".47"
        self.assertEqual(check(),["not_excluded"])
        v["adjusted"]=True
        self.assertEqual(check(),["not_applicable"])

    def test_randomization(self):
        for pool in ['aabbc','aaabbcc','abcddde']:
            draws=list(combinations(pool,3))
            tables=[[[d.count(c),pool.count(c)-d.count(c)] for c in sorted(set(pool))]
                    for d in draws]
            scores=[sum(Fraction(x*x,x+y) for x,y in r) for r in tables]
            for table,s in zip(tables,scores):
                p=model.baseline_balance(table,[3,len(pool)-3],"example").p_value
                self.assertAlmostEqual(p,sum(t<=s for t in scores)/len(draws))

    def test_occupancy(self):
        for n in range(2,6):
            for E in range(1,6):
                histogram=Counter(len(set(a)) for a in product(range(n),repeat=E))
                for k in range(1,min(n,E)+1):
                    self.assertAlmostEqual(model.occupancy(n,E,k),
                                           sum(v for j,v in histogram.items() if j>=k)/n**E)
        self.assertLess(model.occupancy(186,327,164),.01)

    def test_binary_enumeration(self):
        for a,b,c,d in product(range(4),repeat=4):
            f=model.binary_partition(dict(strata=[dict(a=a,b=b,n1=3,n0=3),dict(a=c,b=d,n1=3,n0=3)]))
            def weight(x):
                return comb(3,x)*comb(3,a+b-x)*comb(3,a+c-x)*comb(3,d-a+x)
            cells=[x for x in range(4) if 0<=a+b-x<=3 and 0<=a+c-x<=3 and 0<=d-a+x<=3]
            if len(cells)==1:
                self.assertIsNone(f.p_value)
            else:
                w=[weight(x) for x in cells]
                self.assertAlmostEqual(f.details['centrality'],sum(t for t in w if t>=weight(a))/sum(w))
                self.assertAlmostEqual(f.details['heterogeneity'],sum(t for t in w if t<=weight(a))/sum(w))

    def test_examples(self):
        def read(name):
            return run_audit.run_all(json.loads((root/'research/outcome_examples'/(name+'.json')).read_text()))
        self.assertAlmostEqual(read("checkmate_binary")[0].details["centrality"],.41733941,7)
        self.assertAlmostEqual(read("paramedic2")[0].details["minimum_se"],.13727545,7)
        self.assertFalse(any(f.hit for f in read('paramedic2')))
        self.assertAlmostEqual(read("prevent_pe")[0].details['Fisher exact'][0],.30132)
        self.assertEqual(len([f for f in read('fast_falls') if f.check.endswith('occupancy') and f.p_value>.99]),2)

    def test_model_scope(self):
        r=dict(type='or',a=20,b=30,n1=100,n0=100,adjusted=True,model='logistic',est='0.75',lo='0.70',hi='0.81')
        self.assertTrue(model.binary_precision(r).hit)
        # an adjusted OR whose model is not stated may be Mantel-Haenszel or GEE: skipped
        self.assertEqual(model.binary_precision(dict(r,model=None)).status,'not_applicable')
        self.assertTrue(model.binary_precision(dict(r,model=None,adjusted=False)).hit)
        for field in ('robust','weighted','interaction','imputed'):
            self.assertFalse(any(f.hit for f in consistency.run(dict(ratios=[dict(r,**{field:True})]))))
        for kind in ('rr','or'):
            self.assertFalse(any(f.hit for f in consistency.run(dict(ratios=[dict(r,a=0,type=kind,adjusted=False)]))))
        def audit(**x):
            return counts.run(dict(count_type='event_count',arms=[dict(n=100,**x)]))
        self.assertTrue(any(f.hit for f in audit(n_zero=70,median='1')))
        self.assertTrue(any(f.hit for f in audit(total_events=65,n_any=50,n_zero=70)))
        self.assertFalse(any(f.hit for f in audit(total_events=65,n_any=65,first_event=True)))
        self.assertFalse(any(f.status=='not_excluded' for f in audit(total_events=65)))
        self.assertTrue(any(f.hit for f in audit(total_events=65,n_any=65)))
        spec=dict(arms=[dict(n=100,total_events=70),dict(n=100,total_events=80)],
                  rate_ratio=dict(estimate='1.00',lo='0.99',hi='1.01',model='nb2',variance='expected',covariates=True))
        self.assertTrue(counts.check_rate_ratio(spec)[0].hit)
        spec['rate_ratio']['variance']='robust'
        self.assertFalse(counts.check_rate_ratio(spec)[0].hit)


if __name__=='__main__':
    unittest.main()
