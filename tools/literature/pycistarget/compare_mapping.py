"""Compare every mapped pair, missing input row and set total to the original pycisTarget interval helper."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def reader(path):
    return gzip.open(path,"rt",newline="") if path.name.endswith(".gz") else path.open(newline="")


def compare(regions, bed, result, threshold):
    import pandas as pd
    import pyranges as pr
    from pycistarget.utils import target_to_query

    with reader(regions) as stream:
        rows = [(r["collection"],r["set"],r["chrom"],int(r["start"]),int(r["end"]))
                for r in csv.DictReader(stream,delimiter="\t")]
    unique = dict.fromkeys((c,s,e) for _,_,c,s,e in rows)
    triples = ["Chromosome","Start","End"]
    targets = pr.PyRanges(pd.DataFrame(unique.keys(),columns=triples))
    database = pr.PyRanges(pd.read_csv(bed,sep="\t",comment="#",header=None,usecols=[0,1,2],names=triples))
    # Region mapping has no group-dependent parameters. Map each coordinate once, then
    # expand it to every requested row, including repeats and members of multiple sets.
    upstream = target_to_query(targets,database,fraction_overlap=threshold)
    lookup = defaultdict(Counter)
    for target,db in upstream[["Target","Query"]].itertuples(index=False,name=None):
        lookup[str(target)][str(db)] += 1

    out = result/"products"
    with (out/"mappings.tsv").open(newline="") as stream:
        actual = defaultdict(Counter)
        for r in csv.DictReader(stream,delimiter="\t"):
            n = int(r["input_row"])
            g,s,c,start,end = rows[n-1]
            target = f"{c}:{start}-{end}"
            if (g,s,target)!=(r["collection"],r["set"],r["target_region"]):
                raise ValueError("Incorrect region or set attribution")
            chrom,coords = r["database_region"].rsplit(":",1)
            left,right = map(int,coords.split("-"))
            overlap = min(end,right)-max(start,left)
            if (c!=chrom or overlap!=int(r["overlap_bp"]) or float(r["target_fraction"])!=overlap/(end-start)
                    or float(r["database_fraction"])!=overlap/(right-left)):
                raise ValueError("Overlap arithmetic differs")
            actual[n][r["database_region"]] += 1

    with (out/"unmapped.tsv").open(newline="") as stream:
        nohit = [(int(r["input_row"]),r["collection"],r["set"],r["target_region"])
                 for r in csv.DictReader(stream,delimiter="\t")]
    expected_missing, sets = [],defaultdict(Counter)
    for i,(g,s,c,start,end) in enumerate(rows,1):
        target = f"{c}:{start}-{end}"
        wanted = lookup.get(target,{})
        if actual.get(i,{}) != wanted:
            raise ValueError(f"Original and Java differ at input {i}")
        n = sum(wanted.values())
        sets[g,s].update(input_rows=1,mapped_rows=bool(n),unmapped_rows=not n,mapping_pairs=n)
        if not n:
            expected_missing.append((i,g,s,target))
    if expected_missing!=nohit or set(actual)-set(range(1,len(rows)+1)):
        raise ValueError("Incorrect missing-row disposition")
    with (out/"sets.tsv").open(newline="") as stream:
        counts = {(r["collection"],r["set"]):{k:int(r[k]) for k in
                  ("input_rows","mapped_rows","unmapped_rows","mapping_pairs")} for r in csv.DictReader(stream,delimiter="\t")}
    if counts!=sets:
        raise ValueError("Per-set summaries differ")
    return dict(input_rows=len(rows),unique_query_regions=len(unique),database_regions=len(database),
                region_sets=len(sets),unmapped_rows=len(nohit),mapping_pairs=sum(v['mapping_pairs'] for v in sets.values()),
                distinct_mapped_database_regions=len({k for v in lookup.values() for k in v}),all_pairs_and_multiplicities_match=True,
                study_regions_sha256=digest(regions),database_bed_sha256=digest(bed),
                products_sha256={p.name:digest(p) for p in sorted(out.glob("*.tsv"))})


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("regions","database","result","out"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--fraction",type=float,default=0.4)
    args=ap.parse_args()
    result=compare(args.regions,args.database,args.result,args.fraction)
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
