"""Inventory JSON/JSONL, optionally map source paths, and run a shadow audit.

Run python scripts/intake.py INPUT OUTPUT [--map FILE]. Output must be new.
A source record is one object, one JSONL line, or an array element. Syntax
for mappings is RFC 6901 JSON Pointer. See research/example_map.json.
No external row becomes verified merely by successful mapping.
"""
import argparse
import csv
import json
from pathlib import Path
from collections import Counter
import auto_extract
import run_audit

SECTIONS = ("endpoints","baseline","baselines","count_outcomes",
            "consistency","ambiguous_readings")


def pointer(x, path):
    if path == "":
        return x
    if not path.startswith("/"):
        raise ValueError("expected a JSON Pointer")
    for key in path[1:].split("/"):
        key = key.replace("~1","/").replace("~0","~")
        if isinstance(x,list) and not key.isdecimal():
            raise ValueError("invalid array index")
        x = x[int(key)] if isinstance(x,list) else x[key]
    return x


def fields(x, path=""):
    yield (path, type(x).__name__)
    if isinstance(x,list):
        for v in x:
            yield from fields(v,path+"/*")
    elif isinstance(x,dict):
        for k,v in x.items():
            yield from fields(v,path+"/"+k.replace("~","~0").replace("/","~1"))


def records(root):
    paths = [root] if root.is_file() else sorted(root.rglob("*"))
    for p in paths:
        if not p.is_file() or p.suffix.lower() not in (".json",".jsonl",".ndjson"):
            continue
        name = p.name if root.is_file() else p.relative_to(root).as_posix()
        try:
            with p.open(encoding="utf-8-sig") as f:
                if p.suffix.lower()==".json":
                    data = json.load(f)
                    if data == []:
                        yield name, None, "empty array"
                    elif isinstance(data,list):
                        for i,obj in enumerate(data):
                            yield f"{name}#{i}",obj,None
                    else:
                        yield name,data,None
                else:
                    seen = False
                    for i,line in enumerate(f,1):
                        if not line.strip():
                            continue
                        seen = True
                        try:
                            yield f"{name}:{i}", json.loads(line),None
                        except ValueError as exc:
                            yield f"{name}:{i}",None,str(exc)
                    if not seen:
                        yield name,None,"empty file"
        except (OSError,ValueError) as exc:
            yield name,None,str(exc)


def convert(x, spec):
    paper_id = pointer(x,spec["id"])
    if not isinstance(paper_id,(int,str)) or not str(paper_id).strip():
        raise ValueError("missing record ID")
    doc = {"paper":{"id":str(paper_id),"uncertain":True}}
    for section,path in spec.get("sections",{}).items():
        if section not in SECTIONS:
            raise ValueError("unknown target "+section)
        doc[section] = pointer(x,path)
    if "hr_table" in spec:
        if "endpoints" in doc:
            raise ValueError("specify only one source of endpoints")
        conf = spec["hr_table"]
        rows = pointer(x,conf["path"])
        if not isinstance(rows,list):
            raise ValueError("HR rows must be an array")
        grouped = {}
        for i,row in enumerate(rows):
            item = {k:pointer(row,p) for k,p in conf["fields"].items()}
            name = item.pop("endpoint")
            if not name or not item.get("source"):
                raise ValueError("need endpoint and source")
            if not all(isinstance(item[k],str) for k in ("hr","lo","hi")):
                raise ValueError("HR and CI require original printed strings")
            if not 50 < float(item["level"]) < 100:
                raise ValueError("expected percent confidence level")
            item.update(uncertain=True, input_pointer=conf["path"]+"/"+str(i))
            item.setdefault("label",str(name)+" / row "+str(i+1))
            grouped.setdefault(name,[]).append(item)
        doc["endpoints"]=[dict(name=k,hr_rows=v) for k,v in grouped.items()]
    if "text" in spec:
        if len(doc)!=1:
            raise ValueError("text-only mode cannot overwrite structured sections")
        doc=auto_extract.extract(pointer(x,spec["text"]),str(paper_id))
    return doc


def inspect_record(x, loc, spec, output, idx):
    if not isinstance(x,dict):
        raise ValueError("object required")
    if "findings" in x and ("grade" in x or "paper" in x):
        return dict(state="prior_output")
    if spec is not None:
        x = convert(x,spec)
        (output/f"draft_{idx}.json").write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding="utf8")
    elif not any(k in x for k in SECTIONS) or not isinstance(x.get("paper"),dict):
        state = "metadata" if any(k in x for k in ("pmcid","pmid","doi","download")) else "needs_mapping"
        return dict(state=state)
    eps = x.get("endpoints",[])
    hr = [r for e in eps for r in e.get("hr_rows",[])]
    arms = [a for e in eps for a in e.get("arms",[])]
    tables = ([x["baseline"]] if x.get("baseline") else []) + x.get("baselines",[])
    cells = lambda r: all(r.get(k) not in (None,"","NR","NC") for k in ("hr","lo","hi"))
    event = lambda r: r.get("events_total") is not None or all(r.get(k) is not None for k in ("events_arm1","events_arm0"))
    checks = dict(hr=len(hr), triples=sum(map(cells,hr)), with_D=sum(cells(r) and event(r) for r in hr),
                  with_arm_D=sum(cells(r) and all(r.get(k) is not None for k in ("events_arm1","events_arm0")) for r in hr),
                  no_level=sum("level" not in r or r.get("level_stated") is False for r in hr),
                  no_source=sum(not r.get("source") for r in hr),
                  numeric_print=sum(any(not isinstance(r[k],str) for k in ("hr","lo","hi")) for r in hr if cells(r)),
                  risk=sum(bool(a.get("risk_table",{}).get("at_risk")) for a in arms),
                  censor=sum(bool(a.get("risk_table",{}).get("censored")) for a in arms),
                  landmarks=sum(len(a.get("landmarks",[])) for a in arms), baseline=len(tables),
                  count=len(x.get("count_outcomes",[])),
                  consistency=sum(len(v) for v in x.get("consistency",{}).values() if isinstance(v,list)))
    fs,g=run_audit.evaluate(x)
    draft = spec is not None or run_audit.review_required(x) or bool(x.get("ambiguous_readings"))
    state = "draft" if draft else ("unrated" if g["level"] is None else "structured")
    result = dict(state=state,id=x.get("paper",{}).get("id"),**checks,
                  checks_run=sum(g["checks_run"].values()),
                  level=None if draft else g["level"])
    detail=dict(record=loc,grade=g,findings=[dict(f.to_dict(),category=f.category) for f in fs])
    (output/f"checks_{idx}.json").write_text(json.dumps(detail,ensure_ascii=False,indent=2),encoding="utf8")
    return dict(**result,detail=f"checks_{idx}.json")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--map",type=Path)
    args=parser.parse_args()
    if not args.input.exists() or args.input.resolve() in args.output.resolve().parents:
        parser.error("provide existing input and a new output folder outside it")
    spec=json.loads(args.map.read_text(encoding="utf-8-sig")) if args.map else None
    args.output.mkdir(parents=True, exist_ok=False)
    counts=Counter()
    rows=[]
    for i,(loc,x,err) in enumerate(records(args.input),1):
        try:
            if err:
                raise ValueError(err)
            counts.update(set(fields(x)))
            row=inspect_record(x,loc,spec,args.output,i)
        except Exception as exc:
            row=dict(state="error",error=f"{type(exc).__name__}: {exc}")
        rows.append(dict(record=loc,**row))
    with (args.output/"inventory.csv").open("w",encoding="utf-8-sig",newline="") as fp:
        keys=list(dict.fromkeys(["record","state"]+[k for r in rows for k in r]))
        csvout=csv.DictWriter(fp,fieldnames=keys)
        csvout.writeheader()
        csvout.writerows(rows)
    with (args.output/"paths.csv").open("w",encoding="utf-8-sig",newline="") as fp:
        w=csv.writer(fp)
        w.writerow(["path","type","records"])
        for (p,t),n in sorted(counts.items()):
            w.writerow([p,t,n])
    print(dict(Counter(r["state"] for r in rows)))


if __name__=="__main__":
    main()
