"""Compare original DeStruct deliveries without assuming that cluster numbers or output order are stable."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

NAMES=("breakpoints","libraries","reads")


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest()


def raw_table(path):
    with path.open("rt",encoding="utf8",newline="") as stream:
        yield from csv.DictReader(stream,delimiter="\t")


def load(paths):
    ids={}
    totals = {key:Counter() for key in NAMES}
    breakends=Counter()
    for r in raw_table(paths["breakpoints"]):
        ident=r.pop("prediction_id")
        key=tuple(r[part+"_"+end] for end in ("1","2") for part in ("chromosome","strand","position"))
        if ident in ids:raise ValueError("duplicate prediction "+ident)
        ids[ident]=key
        breakends[key]+=1
        totals["breakpoints"][(key,tuple(sorted(r.items())))]+=1
    for r in raw_table(paths["libraries"]):
        key=ids[r.pop("prediction_id")]
        totals["libraries"][(key,tuple(sorted(r.items())))]+=1
    missing=Counter()
    with paths["reads"].open("rt",encoding="utf8",newline="") as src:
        for line in csv.reader(src,delimiter="\t"):
            if len(line)!=8:raise ValueError("expected eight fields in the original read table")
            ident,library,fragment,end,sequence,quality,comment,filtered=line
            key=ids.get(ident)
            if key is None:missing[filtered]+=1
            totals["reads"][(key,library,fragment,end,sequence,quality,comment,filtered)]+=1
    return dict(hashes={k:sha(v) for k,v in paths.items()},rows=totals,locations=breakends,orphan_read_ends=dict(missing))


def compare(a,b):
    def measure(x,y):
        return dict(left=sum(x.values()),right=sum(y.values()),identical=sum((x&y).values()),
                    left_only=sum((x-y).values()),right_only=sum((y-x).values()))
    return dict(left_sha256=a["hashes"],right_sha256=b["hashes"],oriented_breakends=measure(a["locations"],b["locations"]),
                complete_rows_by_oriented_breakends={k:measure(a["rows"][k],b["rows"][k]) for k in NAMES},
                left_orphan_read_ends=a["orphan_read_ends"],right_orphan_read_ends=b["orphan_read_ends"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("packaged","direct","fixture","out"):p.add_argument("--"+name,required=True,type=Path)
    opts=p.parse_args()
    def outputs(parent):return {k:parent/(k+".tsv") for k in NAMES}
    fixture={k:opts.fixture/f for k,f in zip(NAMES,("SA123_breakpoint_table.csv","SA123_breakpoint_library_table.csv","SA123_breakpoint_read_table.csv"))}
    packaged=load(outputs(opts.packaged));direct=load(outputs(opts.direct));deposited=load(fixture)
    result=dict(packaged_vs_direct=compare(packaged,direct),direct_vs_deposited=compare(direct,deposited))
    with opts.out.open("x",encoding="utf8") as fp:json.dump(result,fp,indent=2);fp.write("\n")
