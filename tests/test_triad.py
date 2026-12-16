"""Regression tests for the active survival audit."""
import json, sys, unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from cox_gap import direct_information, refit, fill_sizes
from forest_local import forest
from censor_grid import censor_test, fit

def data(name):
    return json.loads((ROOT/'tests'/'cases'/name).read_text(encoding='utf-8-sig'))['endpoints']

class Checks(unittest.TestCase):
    def test_score(self):
        a=np.array([[2,2,1,1]])
        b=np.array([[2,1,1,0]])
        z,i,ok=refit(a,b,2)
        w=a*np.exp(z[0])/(a*np.exp(z[0])+b)
        self.assertTrue(ok[0])
        self.assertAlmostEqual(w.sum(),2,places=6)
        self.assertAlmostEqual(i[0],1-((w-.5)**2).sum(),places=6)

    def test_simple_counts(self):
        row=dict(hr=.6,lo=.4,hi=.9,events_total=50)
        self.assertEqual(direct_information(row,None,0)['cap'],12.5)
        r=dict(row,n_arm1=30,n_arm0=20,events_arm1=30,events_arm0=20)
        self.assertEqual(direct_information(r,None,399)['status'],'complete_bound_only')
        self.assertNotIn('cap',direct_information(dict(r,variance='robust'),None,0))
        self.assertNotIn('tail_end',direct_information(dict(r,stratified=True),None,399))

    def test_linking(self):
        e=data('careful/PMC7734005.json')[0]
        row=e['hr_rows'][0]
        self.assertEqual(fill_sizes(row,e)['n_arm1'],21)
        for changed in [dict(partition='Age'),dict(n_total=400),dict(events_arm1=1)]:
            self.assertNotIn('linked',fill_sizes(dict(row,**changed),e))

    def test_narrow_interval(self):
        row=data('round2/retracted_arginine_jcrco2013.json')[0]['hr_rows'][0]
        x=direct_information(row,np.random.default_rng(6),199)
        self.assertTrue(x['above_cap'] and x['both_small'])
        self.assertEqual(x['tail_end'],.005)

    def test_mismatch(self):
        e=data('round2/retracted_lungtime_natmed2025.json')
        p,_=forest(next(t for t in e if t['name']=='PFS'))
        x=next(t for t in p if t['partition']=='PD-L1')
        self.assertEqual((x['events_sum'],x['events_overall']),(173,172))
        self.assertTrue(x['count_mismatch'])

    def test_printed_match(self):
        row=dict(hr=.62,lo=.47,hi=.81,partition='bev')
        p,_=forest(dict(hr_rows=[row,dict(row,lo=.45,hi=.86)]))
        # identical printed HRs are recorded; the rounding-aware p is reported, not a zero
        self.assertTrue(p[0]['printed_match'])
        self.assertGreater(p[0]['p_rounding'],p[0]['p_marginal'])

    def test_reverse(self):
        arms=data('checkmate816.json')[0]['arms']
        r,g=censor_test(arms,399,33)
        self.assertAlmostEqual(r['Q'],.83121678,places=6)
        self.assertGreater(r['p_boot'],.1)
        for table,pair in zip(g['bounds'],[(44,53),(36,51)]):  # report: 44-52 at printed KM; rounding widens
            x=next(z for z in table if z['time']==24)
            self.assertEqual((x['adjacent_lo'],x['adjacent_hi']),pair)

    def test_grid(self):
        arms=data('niagara.json')[1]['arms']
        self.assertEqual(fit(arms)[1].tolist(),[[533,468,423],[530,438,378]])
        self.assertAlmostEqual(censor_test(arms,399,8)[0]['Q'],6.26359,places=4)

    def test_only_risk(self):
        a=dict(n_randomized=20,events=7,risk_table=dict(times=[0,1],at_risk=[20,10]))
        r,t=censor_test([a,a],99,1)
        self.assertEqual(r['status'],'bounds_only')
        self.assertNotIn('p_boot',r)
        self.assertEqual(t['bounds'][0][-1]['low'],3)



class Report(unittest.TestCase):
    """Worked examples of the report (Statistical Checks for Published Clinical Trials)."""
    def test_one_sided_bound(self):
        # profile/unknown interval, not log-symmetric: nearer side must be >= z/sqrt(D/4)
        r=direct_information(dict(hr='0.53',lo='0.41',hi='0.72',events_total=54),None,0)
        self.assertEqual(r['status'],'one_sided')
        self.assertTrue(r['above_cap'])
        self.assertGreater(r['info_ratio'],3)

if __name__=='__main__':
    unittest.main()
