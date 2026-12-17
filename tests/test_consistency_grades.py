import json
import re
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from run_audit import evaluate, report_md
from common import Finding
from grading import grade


def audit(**sections):
    return evaluate({"consistency": sections})


def percent(i, bad=True, table="Table 2"):
    return dict(label=f"item {i}", num=3, den=10, pct="31" if bad else "30", source=table)


def hr_panel(n=5):
    rows = [dict(label=f"row {i}",source="Figure 2",hr="1.00",lo="0.50",hi="2.00")
            for i in range(n)]
    rows[-1]["hr"] = "0.65"
    return dict(endpoints=[dict(name="OS",hr_rows=rows)])


class ConsistencyGrades(unittest.TestCase):
    def test_input_guide(self):
        from validate_input import format_problems
        guide = (ROOT/"INPUT.md").read_text(encoding="utf-8")
        samples = re.findall(r"```json\n(.*?)\n```",guide,re.S)
        self.assertGreaterEqual(len(samples),8)
        for text in samples:
            data = json.loads(text)
            self.assertEqual(format_problems(data)[0],[])
            fs,g = evaluate(data)
            self.assertIn("## Consistency checks",report_md(data,fs,g))
            if data["paper"]["id"]=="consistency-demo":
                self.assertEqual(g["level"],3)

    def test_systematic_thresholds(self):
        for k, n, expected in [(2,2,1),(3,10,2),(3,11,1),(0,10,0)]:
            rows = [percent(i,i<k) for i in range(n)]
            _, result = audit(counts=rows + [rows[0]])
            self.assertEqual(result["level"], expected)
            self.assertEqual(result["consistency_groups"][0]["checked"], n)
        rows = [percent(i,table=str(i)) for i in range(4)]
        self.assertEqual(audit(counts=rows)[1]["level"], 1)
        for r in rows:
            r.update(table_id="one", issue_id="one-cause")
        self.assertEqual(audit(counts=rows)[1]["level"], 1)

    def test_p_reversal(self):
        row = dict(label="response",type="z",stat="0.52",p="<0.001")
        for extra, level in [({},2), (dict(primary=True),2), (dict(primary=True,verified=True),3),
                             (dict(primary=True,verified=True,p="0.050"),1)]:
            fs,g = audit(tests=[dict(row,**extra)])
            self.assertEqual(g["level"],level)
            self.assertEqual(g["tests_run"],0)
            self.assertIsNone(g["min_p"])
        for t in [dict(type="z",stat="5.00",p="<0.001"), dict(type="t",stat="-2.228",df=10,p="0.05"),
                  dict(type="f",stat="1.00",df1=4,df2=4,p=".50"),
                  dict(type="chi2",stat="3.84",df=1,p=".05"),
                  dict(type="r",stat="0.00",df=10,p="1.00")]:
            self.assertEqual(audit(tests=[t])[1]["level"],0)

    def test_wald_inputs(self):
        row = dict(type="or",label="OR",est="1.00",lo="0.50",hi="2.00",p_test="wald",p_value=".001")
        self.assertEqual(audit(ratios=[row])[1]["level"],2)
        self.assertIsNone(audit(ratios=[dict(row,p_test="score")])[1]["level"])
        self.assertEqual(audit(tests=[dict(type="beta_se",beta="0.31",se="0.10",p=".002")])[1]["level"],0)

    def test_count_impact(self):
        row = dict(label="affected",num=54,den=45,pct="100",source="T1")
        for extra in ({}, {"verified":True}, {"verified":True,"impact":"material"},
                      {"impact":"material","justification":"Unverified"},
                      {"verified":True,"impact":"material","justification":" "}):
            fs,g = audit(counts=[dict(row,**extra)])
            self.assertEqual(g["level"],1)
            self.assertEqual(fs[0].severity,"C1")
        reviewed = dict(row,verified=True,impact="material",justification="Changes the treatment comparison.")
        self.assertEqual(audit(counts=[reviewed])[1]["level"],2)
        self.assertEqual(audit(counts=[dict(reviewed,primary=True,impact="severe")])[1]["level"],3)
        part = dict(label="subgroup",overall={"n":5,"events":6},rows=[dict(sub="A",n=5,events=6)])
        self.assertEqual(audit(partitions=[part])[1]["level"],1)

    def test_repeated_counts(self):
        for bad,total,level in [(2,2,1),(3,10,2),(3,11,1)]:
            rows = [dict(label=str(i),num=12 if i<bad else 10,den=10,pct="100",source="T")
                    for i in range(total)]
            _,g = audit(counts=rows+[rows[0]])
            group = next(r for r in g["consistency_groups"] if r["family"]=="A.cons.num_le_den")
            self.assertEqual((group["failed"],group["checked"],g["level"]),(bad,total,level))

    def test_hr_form_does_not_escalate(self):
        rows = [dict(label=str(i),hr="0.80",lo="0.50",hi="2.00",source="Table 3") for i in range(4)]
        ext = dict(endpoints=[dict(name="OS",hr_rows=rows)])
        fs,g = evaluate(ext,mc=0,bootstrap=0)
        self.assertEqual(g["level"],1)
        self.assertEqual(g["consistency_counts"]["C1"],4)
        group = next(r for r in g["consistency_groups"] if r["family"]=="A.hr.form")
        self.assertEqual((group["failed"],group["checked"],group["systematic"]),(4,4,False))
        self.assertIn("Exempt from frequency rule",report_md(ext,fs,g))
        rows[0].update(ci_method="wald")
        fs,g = evaluate(ext,mc=0,bootstrap=0)
        self.assertTrue(any(f.check=="A.hr.log_symmetry" and f.hit for f in fs))
        self.assertGreaterEqual(g["level"],2)

    def test_hr_isolated(self):
        ext = hr_panel()
        fs,g = evaluate(ext,mc=0,bootstrap=0)
        self.assertEqual(g["level"],2)
        self.assertEqual(g["consistency_counts"],dict(C1=0,C2=1,C3=0))
        self.assertIn("1/5 comparable HR intervals",report_md(ext,fs,g))
        self.assertIn("only asymmetric HR interval"," ".join(g["reasons"]))
        self.assertFalse(any(r["systematic"] for r in g["consistency_groups"]))
        self.assertEqual(g["tests_run"],0)
        ext["endpoints"][0]["hr_rows"][0]["hr"] = "0.70"
        fs,g = evaluate(ext,mc=0,bootstrap=0)
        self.assertEqual(g["level"],1)
        self.assertEqual(g["consistency_counts"]["C1"],2)

    def test_hr_small_gap_and_rounding(self):
        ext = hr_panel()
        row = ext["endpoints"][0]["hr_rows"][-1]
        for value,expected in [("0.99",0),("0.90",1),("0.84",1),("0.82",2)]:
            row["hr"] = value
            fs,g = evaluate(ext,mc=0,bootstrap=0)
            self.assertEqual(g["level"],expected,value)

    def test_hr_alternative_reading(self):
        ext,alt = hr_panel(),hr_panel()
        alt["endpoints"][0]["hr_rows"][-1]["hr"] = "0.90"
        fs,g = evaluate(ext,[alt],mc=0,bootstrap=0)
        self.assertEqual(g["level"],1)

    def test_hr_no_source(self):
        ext = hr_panel()
        for r in ext["endpoints"][0]["hr_rows"]:
            r.pop("source")
        self.assertEqual(evaluate(ext,mc=0,bootstrap=0)[1]["level"],1)
        ext["endpoints"][0]["table_id"] = "Table 3"
        self.assertEqual(evaluate(ext,mc=0,bootstrap=0)[1]["level"],2)

    def test_hr_panel_membership(self):
        for change in (dict(level=90),dict(hr_model="cox"),dict(ci_group="different"),
                       dict(source="Table 1"),dict(covariates=True),dict(partition="Age"),
                       dict(ci_method="profile"),dict(ci_method="wald"),dict(hi=None)):
            with self.subTest(change=change):
                ext = hr_panel()
                rows = ext["endpoints"][0]["hr_rows"]
                rows[0].update(change)
                fs,g = evaluate(ext,mc=0,bootstrap=0)
                f = next(x for x in fs if x.check=="A.hr.form" and x.hit)
                self.assertEqual(f.review["hr_pattern"]["checked"],4)
                self.assertEqual(f.severity,"C1")

    def test_hr_panel_duplicates(self):
        ext = hr_panel()
        rows = ext["endpoints"][0]["hr_rows"]
        rows[0]["issue_id"] = rows[1]["issue_id"] = "repeat"
        fs,_ = evaluate(ext,mc=0,bootstrap=0)
        f = next(x for x in fs if x.check=="A.hr.form" and x.hit)
        self.assertEqual(f.review["hr_pattern"]["checked"],4)
        self.assertEqual(f.severity,"C1")

    def test_hr_panel_different_endpoints(self):
        ext = hr_panel(4)
        ext["endpoints"].append(dict(name="PFS",hr_rows=[dict(ext["endpoints"][0]["hr_rows"][0])]))
        fs,_ = evaluate(ext,mc=0,bootstrap=0)
        f = next(x for x in fs if x.check=="A.hr.form" and x.hit)
        self.assertEqual(f.review["hr_pattern"]["checked"],4)
        self.assertEqual(f.severity,"C1")

    def test_independence_and_frequency(self):
        a = dict(label="primary",values={"text":20,"table":24},primary=True,verified=True,
                 source="T1",independent_group="A")
        b = dict(label="falls",counts=[20,3],n=25,n_any=5,source="T2",disjoint=True,exhaustive=True)
        self.assertEqual(audit(frequencies=[b])[1]["level"],1)
        self.assertIsNone(audit(frequencies=[dict(b,exhaustive=False)])[1]["level"])
        for group, expected in [("A",2),("B",3)]:
            row = dict(b,verified=True,independent_group=group,impact="material",
                       justification="Changes the number of affected participants.")
            self.assertEqual(audit(cross_refs=[a],frequencies=[row])[1]["level"],expected)
        same = dict(a,issue_id="linked")
        self.assertEqual(audit(cross_refs=[same],frequencies=[dict(row,issue_id="linked")])[1]["level"],2)

    def test_markdown_all_rows_and_unrated(self):
        skip = dict(label="paired",type="t",p=".01",paired=True,source="a|b")
        self.assertIsNone(audit(tests=[skip])[1]["level"])
        fs,g = audit(tests=[skip], counts=[percent(i,i<1) for i in range(24)])
        md = report_md({},fs,g)
        self.assertEqual(md.count("| A.cons.pct | item "),24)
        for label in ["Skipped", "Pass", "C1", "a&#124;b", "1/24"]:
            self.assertIn(label,md)
        self.assertEqual(grade([Finding("A.cons.test_p","A","cannot_determine","x","")])["level"],None)

    def test_sato(self):
        folder = ROOT/"research/binary_count_pilot/sato2011"
        for path, raw in [("baseline_auto.json",7),("baseline_with_p.json",8)]:
            ext = json.loads((folder/path).read_text(encoding="utf-8-sig"))
            fs,g = evaluate(ext)
            self.assertEqual(g["level"],2)
            self.assertEqual(g["consistency_counts"]["C2"],raw)
            groups = {r["family"]:(r["failed"],r["checked"]) for r in g["consistency_groups"]}
            self.assertEqual(groups["A.cons.test_p.categorical"], (7,7))
            self.assertEqual(groups["A.cons.test_p.continuous"], (0,5))

    def test_audit_p_boundaries(self):
        for p,l in [(0.0009,3),(.001,2),(.01,1),(.05,0)]:
            self.assertEqual(grade([Finding("B.binary.rare","B","pass","x","",p_value=p)])["level"],l)

    def test_ambiguous(self):
        row = dict(label="p",type="z",stat="0.52",p="<0.001",primary=True,verified=True)
        main = {"consistency":{"tests":[row]}}
        alt = {"consistency":{"tests":[dict(row,p=".60")]}}
        fs,g = evaluate(main,[alt])
        self.assertIsNone(g["level"])
        self.assertIn("Undecided",report_md(main,fs,g))
