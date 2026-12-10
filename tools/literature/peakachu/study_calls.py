"""Measure two-anchor matches to public P003 caller components at fixed probability cutoffs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ASSAYS={
    "H1-HiC": ("H1ESC-HiC.Feng.loops.10kb.bedpe","H1ESC-HiC.Job.loops.4DNFI4PMUZNU.10kb.bedpe"),
    "H1-MicroC": ("H1ESC-MicroC.Feng.loops.10kb.bedpe","H1ESC-MicroC.Job.loops.4DNFI3RMWQ85.10kb.bedpe"),
    "HFF-HiC": ("HFFc6-HiC.Feng.loops.10kb.bedpe","HFFc6-HiC.Job.loops.4DNFI212GCZW.10kb.bedpe"),
    "HFF-MicroC": ("HFFc6-MicroC.Feng.loops.10kb.bedpe","HFFc6-MicroC.Job.loops.4DNFIIQP46FO.10kb.bedpe"),
    "HFF-PLAC": ("HFFc6.PLAC-H3K4me3.peakachu.clustered.5kb.bedpe",),
}


def coordinates(file,chrom,res):
    with file.open() as f:
        rows=[row for row in csv.reader(f,delimiter="\t") if row[0]==row[3]==chrom]
    coords=[]
    for row in rows:
        s1,e1,s2,e2=map(int,[row[1],row[2],row[4],row[5]])
        assert e1-s1==e2-s2==res and s1%res==s2%res==0 and s1<s2,(file,row)
        coords.append((s1,s2))
    return np.array(sorted(set(coords)),dtype=int).reshape(-1,2),len(rows)


def matches(query,reference):
    if not len(reference) or not len(query):
        return 0
    dist,_=cKDTree(reference).query(query,k=1,p=np.inf)
    return int(np.sum(dist<np.minimum((query[:,1]-query[:,0])*.2,15000)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["maps","source","direct","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    results=[]
    for assay,files in ASSAYS.items():
        m=json.loads((args.maps/assay/"map.json").read_text()); res=m["resolution"]; chrom=m["chromosome"]
        for filename in files:
            published,nrows=coordinates(args.source/filename,chrom,res)
            for threshold in ("0.80","0.90","0.95"):
                called,ncalled=coordinates(args.direct/assay/("loops-"+threshold+".bedpe"),chrom,res)
                exact=len(set(map(tuple,called)) & set(map(tuple,published)))
                dp=matches(called,published)
                dr=matches(published,called)
                reachable=(published[:,1]-published[:,0]>=7*res) & (published[:,1]-published[:,0]<=300*res)
                results.append(dict(assay=assay,source_component=filename,chromosome=chrom,resolution=res,
                     probability_cutoff=threshold,raw_published_rows=nrows,distinct_published=len(published),
                     published_in_score_distance_range=int(np.sum(reachable)),transferred_calls=ncalled,
                     distinct_transferred=len(called),exact_anchor_pairs=exact,
                     transferred_with_published_match=dp,published_with_transferred_match=dr,
                     transferred_match_fraction=dp/len(called) if len(called) else None,
                     published_match_fraction=dr/len(published) if len(published) else None))
    with args.out.open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(results)


if __name__=="__main__":
    main()
