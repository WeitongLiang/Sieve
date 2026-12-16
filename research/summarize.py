"""Build review tables from the intake directory without re-reading labels."""
from pathlib import Path
import csv
import json
import sys

out = Path(__file__).resolve().parent
source = Path(sys.argv[1])
with (source/"inventory.csv").open(encoding="utf-8-sig") as fp:
    entries = list(csv.DictReader(fp))

def save(name, rows):
    with (out/name).open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)

coverage,landmarks,baselines=[],[],[]
for row in entries:
    if row["state"]!="structured":
        continue
    paper = row["record"]
    checks = json.loads((source/row["detail"]).read_text(encoding="utf8"))
    sensitivity=checks["sensitivity"]
    coverage.append({k:v for k,v in row.items() if k not in ("detail","state","legacy_level_if_structured")})
    for i,result in enumerate(sensitivity["balance"],1):
        if not result:
            continue
        r=dict(record=paper,table=i)
        for key,x in result.items():
            if isinstance(x,dict):
                r.update({key+"_"+k:v for k,v in x.items()})
            else:
                r[key]=x
        baselines.append(r)
    for v in sensitivity["contrasts"]:
        r=dict(record=paper,endpoint=v["endpoint"],first=v["arms"][0],second=v["arms"][1],
               time=v["t"],no_boundary_exits=v["aligned"],skip=v.get("skip",""))
        if "diff" in v:
            for arm in ("first","second"):
                for k,x in v[arm].items():
                    r[arm+"_"+k]=x
            r.update(diff_lower=v["diff"][0],diff_upper=v["diff"][1])
        landmarks.append(r)
save("coverage.csv",coverage)
save("landmarks.csv",landmarks)
save("balance.csv",baselines)
print(len(coverage),"records;",len(landmarks),"landmark scenarios;",len(baselines),"tables")
