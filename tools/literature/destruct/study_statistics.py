"""Check deletion-overlap distributions for the four P011 populations."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


def compare(a, b):
    counts = Counter(a + b)
    seen = 0
    ranks = {}
    for val, count in sorted(counts.items()):
        ranks[val] = seen + (count + 1)/2
        seen += count
    n, m = len(a), len(b)
    u = sum(ranks[x] for x in a) - n*(n+1)/2
    total = n+m
    tau = sum(size**3-size for size in counts.values())
    sigma = math.sqrt(n*m/12*((total+1)-tau/(total*(total-1))))
    extreme = max(u, n*m-u)
    p = min(1, math.erfc((extreme-n*m/2-0.5)/(math.sqrt(2)*sigma)))
    return dict(n_baseline=n, n_comparison=m, u_baseline=u, u_comparison=n*m-u, two_sided_p=p)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("rows", type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--upstream", action="store_true", help="Compare against the versions of scipy and statannotations in the authors' code")
    args=p.parse_args()
    data=args.rows.read_bytes()
    groups=defaultdict(list)
    for r in csv.DictReader(data.decode().splitlines(),delimiter="\t"):
        if r["type"]=="deletion":
            groups[r["condition"]].append(int(r["overlap_bases"])/int(r["span"]))
    order=("T0","2month_DMSO","1month_sgFANCM","2month_RP2119")
    summaries={s:dict(n=len(groups[s]),median=median(groups[s]),minimum=min(groups[s]),maximum=max(groups[s]))
               for s in order}
    results={s:compare(groups["T0"],groups[s]) for s in order[1:]}
    versions={}
    if args.upstream:
        from importlib.metadata import version
        from statannotations.stats.StatTest import StatTest
        import sys
        versions={name:version(name) for name in ["numpy","scipy","statannotations"]}
        versions["python"]=sys.version.split()[0]
        if versions!={"numpy":"1.26.4","scipy":"1.13.1","statannotations":"0.7.2","python":"3.9.19"}:
            raise ValueError("Upstream runtime differs from the tested study versions")
        test=StatTest.from_library("Mann-Whitney")
        for condition,r in results.items():
            v=test(groups["T0"],groups[condition])
            if v.stat_value!=r["u_baseline"] or abs(v.pvalue-r["two_sided_p"])>1e-14:
                raise ValueError("Published statistical package comparison differs: "+condition)
            r["upstream_u"]=v.stat_value
            r["upstream_two_sided_p"]=v.pvalue
    result=dict(status="PASS",input_sha256=hashlib.sha256(data).hexdigest(),summaries=summaries,
                tests=results,pinned_statistical_versions=versions)
    with args.out.open("x",encoding="utf8",newline="\n") as h:
        json.dump(result,h,indent=2)
        h.write("\n")


if __name__=="__main__":
    main()
