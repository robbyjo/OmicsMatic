#!/usr/bin/env python3
"""Extract three complete autosomal cis matrices and matching published training labels from the authors' GM12878 example."""
import argparse
import hashlib
import json
from pathlib import Path

MAP_SHA="7c964cff9cf620448205d51c1ebf4f46db867d1e1fb557ddc15be1bf8bd67685"
LOOP_SHA="1f2a72f898fa012f77cd41708b7bb17999d4478550deea98eefcf036d8f9faea"
CHROMS=("chr19","chr21","chr22")
def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):h.update(chunk)
    return h.hexdigest()

def main():
    import cooler
    import pandas as pd
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--map",required=True,type=Path)
    p.add_argument("--positives",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    if digest(a.map)!=MAP_SHA or digest(a.positives)!=LOOP_SHA:
        p.error("The original contact map or training annotation digest differs from the published source receipt.")
    a.out.mkdir(parents=True,exist_ok=False)
    source=cooler.Cooler(str(a.map))
    bins=[];tables=[];per_chrom={};offset=0
    for name in CHROMS:
        chrom=source.bins().fetch(name).copy()
        chrom["chrom"]=chrom.chrom.astype(str)
        start,_=source.extent(name)
        pixels=source.matrix(balance=False,as_pixels=True).fetch(name)
        pixels["bin1_id"]+=offset-start; pixels["bin2_id"]+=offset-start
        per_chrom[name]={"bins":len(chrom),"stored_cis_pixels":len(pixels),"raw_cis_contacts":int(pixels["count"].sum())}
        bins.append(chrom);tables.append(pixels);offset+=len(chrom)
    out=a.out/"rao-gm12878-chr19-21-22.10kb.cool"
    b=pd.concat(bins,ignore_index=True)
    cooler.create_cooler(str(out),b,pd.concat(tables,ignore_index=True),ordered=True,assembly="hg19",
                         dtypes={"count":tables[0]["count"].dtype})
    src=a.positives.read_bytes().splitlines(keepends=True)
    keep=[row for row in src if row.split()[0].decode() in CHROMS and row.split()[0]==row.split()[3]]
    labels=a.out/"gm12878-h3k27ac-hichip.chr19-21-22.bedpe"
    labels.write_bytes(b"".join(keep))
    check=cooler.Cooler(str(out))
    for name in CHROMS:
        original=source.matrix(balance=False,as_pixels=True).fetch(name)["count"].to_numpy()
        observed=check.matrix(balance=False,as_pixels=True).fetch(name)["count"].to_numpy()
        assert (original==observed).all()
        w1=source.bins().fetch(name)["weight"].reset_index(drop=True)
        w2=check.bins().fetch(name)["weight"].reset_index(drop=True)
        assert w1.equals(w2)
    per_chrom={k:dict(v,positive_loops=sum(row.split()[0].decode()==k for row in keep)) for k,v in per_chrom.items()}
    receipt={"original_map_sha256":MAP_SHA,"original_bedpe_sha256":LOOP_SHA,"resolution":int(check.binsize),
             "assembly":"hg19","records":per_chrom,"map_sha256":digest(out),"labels_sha256":digest(labels),
             "note":"Cis pixels only, preserving complete chromosome coordinates, original raw counts and balancing weights."}
    (a.out/"reference.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")
    print(json.dumps(receipt))
if __name__=="__main__":main()
