import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
sys.path.insert(0,str(ROOT/"research"))
import intake
import run_audit
from common import Finding


class Workflow(unittest.TestCase):
    def test_empty_and_draft(self):
        for x in ({},{"pmcid":"A"},{"paper":{"id":"id"},"endpoints":[]}):
            self.assertIsNone(run_audit.evaluate(x)[1]["level"])
        data = intake.auto_extract.extract("3/10 (20%)")
        self.assertTrue(run_audit.evaluate(data)[0][0].hit)
        self.assertIsNone(run_audit.evaluate(data)[1]["level"])

    def test_variants(self):
        def b(p):
            return Finding("B.test","B","flag" if p<.01 else "pass","x","",p_value=p)
        for alt in ([],[b(.2)],[b(.001),b(.001)]):
            fs=run_audit.union_over_readings([b(.00001)],[alt])
            self.assertFalse(fs[0].hit)
            self.assertTrue(all(f.p_value>=.2 for f in fs))
        a=Finding("A.cox.information","A","fail","x","",severity="strong")
        c=Finding("A.cox.information","A","fail","x","",severity="weak")
        self.assertEqual(run_audit.union_over_readings([a],[[c]])[0].severity,"weak")

    def test_import(self):
        spec=json.loads((ROOT/"research/example_map.json").read_text())
        data=json.loads((ROOT/"research/example.jsonl").read_text())
        draft=intake.convert(data,spec)
        self.assertIsNone(run_audit.evaluate(draft)[1]["level"])
        self.assertEqual(draft["endpoints"][0]["hr_rows"][0]["lo"],"0.60")
        data["tables"]["effects"][0]["estimate"]=.8
        with self.assertRaises(ValueError):
            intake.convert(data,spec)
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/"input.jsonl"
            path.write_text('{}\nxxx\n{"paper":{}}\n')
            self.assertEqual([bool(err) for _,_,err in intake.records(path)],[False,True,False])

if __name__=="__main__":
    unittest.main()
