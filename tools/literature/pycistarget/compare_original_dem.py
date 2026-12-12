"""Measure the DEM original software profile against an independently computed rank-sum table."""
import argparse
import collections
import csv
import json
import math
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(original, original_hits, native, contrast, name, atol=2e-12, rtol=2e-11):
    source=rows(original)
    found=[r for r in rows(native/"statistics.tsv") if r["contrast"]==contrast and r["selected"].lower()=="true"]
    actual_hits=[r for r in rows(native/"hits.tsv") if r["contrast"]==contrast]
    by_id={v["motif"]:v for v in found}
    assert len(by_id)==len(found)
    wanted={r["motif"] for r in source}
    assert set(by_id)==wanted,(name,"motif membership",sorted(set(by_id)^wanted)[:20])
    errors=collections.defaultdict(float)
    for s in source:
        actual=by_id[s["motif"]]
        for old,new in (("Log2FC","log2fc"),("Adjusted_pval","adjusted_p"),("Mean_fg","mean_fg"),("Mean_bg","mean_bg")):
            a,b=float(s[old]),float(actual[new])
            assert math.isclose(a,b,abs_tol=atol,rel_tol=rtol),(name,s["motif"],new,a,b)
            errors[new]=max(errors[new],abs(a-b))
    source_rows=rows(original_hits)
    hit_source=[(r.get("motif") or r["key"],r["region"]) for r in source_rows
                if r.get("space","Database")=="Database"]
    hit_native=[(r["motif"],r["region_id"]) for r in actual_hits]
    assert collections.Counter(hit_source)==collections.Counter(hit_native),(name,"motif-region membership")
    return dict(profile=name,selected_motifs=len(wanted),matched_motif_region_hits=len(hit_native),
                selected_motif_ids_exact=True,hit_ids_exact=True,maximum_absolute_error=dict(errors))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original",type=Path,required=True)
    p.add_argument("--original-hits",type=Path,required=True)
    p.add_argument("--native",type=Path,required=True)
    p.add_argument("--contrast",required=True)
    p.add_argument("--name",required=True)
    p.add_argument("--atol",type=float,default=2e-12)
    p.add_argument("--rtol",type=float,default=2e-11)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();d=compare(a.original,a.original_hits,a.native,a.contrast,a.name,a.atol,a.rtol)
    with a.out.open("x",encoding="utf-8") as f:json.dump(d,f,indent=2);f.write("\n")
    print(json.dumps(d))


if __name__=="__main__":
    main()
