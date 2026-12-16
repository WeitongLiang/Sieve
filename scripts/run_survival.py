"""One stand-alone survival audit. Does not use legacy grades, baseline tests or outcome labels.

python scripts/run_survival.py tests/cases research/direct --study-snapshot
python scripts/run_survival.py extraction.json output_dir
"""
from pathlib import Path
from collections import Counter
import argparse,csv,json
import hashlib
import numpy as np
from cox_gap import direct_information, fill_sizes
from forest_local import forest
from censor_grid import censor_test
from run_audit import review_required


def csvout(path,rows):
    with path.open("w",encoding="utf-8-sig",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)


def run(inputs,dest,snapshot=False,mc=3999,bootstrap=19999,seed=736890):
    if mc<0 or bootstrap<1:raise ValueError("invalid replicate counts")
    dest.mkdir(exist_ok=True,parents=True)
    paths=sorted(inputs.rglob("*.json")) if inputs.is_dir() else [inputs]
    if inputs.is_dir() and (inputs.resolve()==dest.resolve() or inputs.resolve() in dest.resolve().parents):
        raise ValueError("output must be outside input")
    audit,information_rows,partitions,forests,censor,grids=[],[],[],[],[],[]
    count=Counter()
    for p in paths:
        name=p.relative_to(inputs).as_posix() if inputs.is_dir() else p.name
        record={"record":name}
        if p.name.endswith(".findings.json"):
            count["prior_output"]+=1
            continue
        outputs=[information_rows,partitions,forests,censor,grids]
        before=[len(t) for t in outputs]
        try:
            x=json.loads(p.read_text(encoding="utf-8-sig"))
            if not isinstance(x,dict) or "paper" not in x or 'findings' in x:
                raise ValueError("expected one extraction")
            if review_required(x) or x.get('ambiguous_readings'):
                raise ValueError("draft or unresolved readings")
            if snapshot and name=="lungtime_os_forest.json":
                audit.append(dict(record,status="duplicate_OS_use_round2"))
                continue
            hr0,ff0,cc0=len(information_rows),len(forests),len(censor)
            for ep in x.get("endpoints",[]):
                key=dict(record,endpoint=ep["name"])
                hrrows=ep.get("hr_rows",[])
                for idx,original in enumerate(hrrows):
                    r=fill_sizes(original,ep)
                    row=dict(key,row=idx+1,label=r.get("label"),source=r.get("source"),hr=r.get("hr"),
                             lo=r.get("lo"),hi=r.get("hi"),d1=r.get("events_arm1"),d0=r.get("events_arm0"),
                             d=r.get("events_total"),n1=r.get("n_arm1"),n0=r.get("n_arm0"),
                             variance=r.get("variance") or "model_default",level=r.get("level",95),
                             level_origin="reported" if "level" in r and r.get("level_stated",True) else "default",
                             ties=r.get("ties") or "efron_default",ci=r.get("ci_method") or "unknown")
                    row['linked']=bool(r.get('linked'))
                    if any(r.get(k) in ('NC','NR','',None) for k in ('hr','lo','hi')):
                        analysis=dict(status='non_numeric_or_missing')
                    else:
                        token=json.dumps([seed,ep['name'],idx,r],sort_keys=True).encode()
                        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(token).digest()[:8],'big'))
                        analysis=direct_information(r,rng,mc)
                    arms=ep.get("arms",[])
                    if analysis.get('status')=='censored_mc' and len(arms)==2 and idx==0:
                        totals=[a.get('n_randomized') for a in arms]
                        if None not in totals and totals!=[row['n1'],row['n0']]:
                            row['population_review']='HR sizes differ from arm totals'
                    information_rows.append(dict(row,**analysis))
                parts,summary=forest(ep)
                partitions.extend([dict(key,**v) for v in parts])
                if parts:forests.append(dict(key,**summary))
                arms=ep.get("arms",[])
                if len(arms)!=2 or not all(a.get("risk_table") for a in arms):
                    continue
                try:
                    v,g=censor_test(arms,bootstrap,seed+43711)
                    censor.append(dict(key,**v))
                    grids.append(dict(key,**g))
                except (ValueError,KeyError,TypeError,IndexError) as err:
                    censor.append(dict(key,status="skip",reason=str(err)))
            audit.append(dict(record,status="examined",HR=len(information_rows)-hr0,
                              forest_endpoints=len(forests)-ff0,risk_pairs=(len(censor)-cc0)))
        except (ValueError,TypeError,KeyError,ArithmeticError,AttributeError) as exc:
            for t,n in zip(outputs,before):
                del t[n:]
            audit.append(dict(record,status="review",reason=str(exc)))
    for file,rows in [('records',audit),('information',information_rows),('partitions',partitions),
                      ('forest',forests),('censor',censor)]:
        csvout(dest/(file+'.csv'),rows)
    (dest/'grid_details.json').write_text(json.dumps(grids,indent=1,ensure_ascii=False)+'\n',encoding="utf8")
    status={label:dict(Counter(v["status"] for v in rows)) for label,rows in
            [('input',audit),('information',information_rows),('forest',forests),('censor_readings',censor)]}
    status["ignored"]=dict(count)
    status.update(seed=seed,mc=mc,bootstrap=bootstrap)
    status["scope"]="Research diagnostics conditional on stated or working assumptions. No global level."
    (dest/"summary.json").write_text(json.dumps(status,indent=2)+"\n",encoding="utf8")
    print(json.dumps(status,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--study-snapshot",action="store_true",help="drop the redundant LungTIME OS extraction in tests/cases")
    parser.add_argument("--mc",type=int,default=3999,help="Cox simulations per scenario, zero skips")
    parser.add_argument("--bootstrap",type=int,default=19999)
    parser.add_argument("--seed",type=int,default=736890)
    a=parser.parse_args()
    run(a.input,a.output,a.study_snapshot,a.mc,a.bootstrap,a.seed)
