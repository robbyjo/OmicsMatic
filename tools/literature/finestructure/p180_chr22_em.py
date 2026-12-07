"""Compare all deterministic output tables from direct and packaged chromosome 22 EM runs."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import mean, median

MATRICES = ("chunkcounts.out","chunklengths.out","mutationprobs.out","regionchunkcounts.out","regionsquaredchunkcounts.out")

def read_em(path, ids):
    records={}
    for line in path.read_text().splitlines():
        s=line.split()
        if not s:continue
        if len(s)==1:
            name=s[0]
            if name in records:raise ValueError("Repeated recipient")
            records[name]=[]
        else:
            if len(s)!=5 or int(s[0])!=len(records[name]):raise ValueError("Invalid EM records")
            row=list(map(float,s[1:]))
            if not all(math.isfinite(n) for n in row):raise ValueError("Nonfinite EM value")
            records[name].append(row)
    if list(records)!=ids or any(len(values)!=11 for values in records.values()):raise ValueError("Original 10-iteration EM run is incomplete")
    ne=[values[-1][-2] for values in records.values()]
    mu=[values[-1][-1] for values in records.values()]
    return dict(recipients=len(ids),updates=10,rows=sum(map(len,records.values())),mean_ne=mean(ne),mean_mutation=mean(mu),
                final_min_ne=min(ne),final_max_ne=max(ne),final_min_mutation=min(mu),final_max_mutation=max(mu),
                median_relative_change_ne_last_two=median(abs(v[-1][-2]-v[-2][-2])/v[-2][-2] for v in records.values()),
                median_relative_change_mutation_last_two=median(abs(v[-1][-1]-v[-2][-1])/v[-2][-1] for v in records.values()),
                recipients_changing_ne_more_than_one_percent=sum(abs(v[-1][-2]/v[-2][-2]-1)>.01 for v in records.values()),
                recipients_changing_mutation_more_than_one_percent=sum(abs(v[-1][-1]/v[-2][-1]-1)>.01 for v in records.values()),
                max_change_ne_last_two=max(abs(v[-1][-2]-v[-2][-2]) for v in records.values()),
                max_change_mutation_last_two=max(abs(v[-1][-1]-v[-2][-1]) for v in records.values()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["direct","packaged","ids","jar","executable","receipt"]:
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    names=[s.split()[0] for s in a.ids.read_text().splitlines()]
    if len(names)!=36 or len(set(names))!=36:raise ValueError("Expected exactly 36 distinct source recipients")
    checked={}
    for ext in ["EMprobs.out",*MATRICES,"priorprobs.out"]:
        x,y=[Path(str(prefix)+"."+ext).read_bytes() for prefix in [a.direct,a.packaged]]
        if x!=y:raise ValueError("Original versus packaged table differs: "+ext)
        checked[ext]={"bytes":len(x),"equal":True,"sha256":sha256(x).hexdigest()}
    source=Path(str(a.direct)+".EMprobs.out")
    r=dict(status="PASS",jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),study="P180",chromosome=22,subjects=36,markers=12423,
        ten_original_updates=read_em(source,names),source_executable_sha256=sha256(a.executable.read_bytes()).hexdigest(),
        complete_number_tables=checked,sampling="Direct default sampled copying paths, packaged -s 0; seven deterministic output tables compared without any comparison to random paths.")
    a.receipt.write_text(json.dumps(r,indent=2)+"\n",encoding="utf8")
if __name__=="__main__":main()
