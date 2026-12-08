"""Independently recompute all whole-genome P0 and overlap denominators from the public EIGENSTRAT bytes."""
import argparse
from itertools import combinations
import json
from pathlib import Path
from statistics import median

import numpy as np

from study_compare import read_results
from study_prepare import COHORTS,OMIX,SOURCE,classify,read_book,sha

def bits(mask):
    return int.from_bytes(np.packbits(mask,bitorder="little").tobytes(),"little")
def check(root,omix):
    for name,h in SOURCE.items():assert sha(omix/name)==h
    meta,_=read_book(root/"table.xlsx")
    by_iid={r[2]:r for r in meta if r[2]}
    ids=[row.split()[0] for row in (omix/"OMIX007494-05.ind").read_text().splitlines()]
    chrom=np.fromiter((int(line.split()[1]) for line in (omix/"OMIX007494-03.snp").open()),dtype=np.int16)
    autosomal=chrom<=22
    g=np.memmap(omix/"OMIX007494-01.geno",mode="r",dtype=np.uint8).reshape(-1,208)
    assert len(chrom)==len(g)==1233013
    # Copy each public genotype column into three packed sets. Operate on original ASCII codes independently of PLINK conversion.
    masks={}
    for i,name in enumerate(ids):
        c=g[:,i][autosomal]
        masks[name]=(bits(c!=ord("9")),bits(c==ord("0")),bits(c==ord("1")),bits(c==ord("2")))
    output={}
    for group in COHORTS:
        members=[name for name in ids if classify(by_iid[name])==group]
        _,called=read_results(root/"native"/group/"Read_Results.tsv")
        raw={}
        for a,b in combinations(members,2):
            present_a,zero_a,het_a,two_a=masks[a];present_b,zero_b,het_b,two_b=masks[b]
            present=present_a&present_b
            n=present.bit_count()
            heterozygous=(present&(het_a|het_b)).bit_count()
            opposite=((zero_a&two_b)|(two_a&zero_b)).bit_count()
            key=tuple(sorted((a,b)))
            if n:raw[key]=(n,(opposite+0.5*heterozygous)/n)
            else:assert key not in called
        m=median(p for n,p in raw.values())
        assert raw.keys()==called.keys()
        raw_error=norm_error=0.0
        for k,(n,v) in raw.items():
            c=called[k];assert n==int(c["OverlapNSNPs"])
            raw_error=max(raw_error,abs(float(c["Nonnormalized_P0"])-v))
            norm_error=max(norm_error,abs(float(c["P0_mean"])-v/m))
        assert raw_error<1e-12 and norm_error<1e-12
        output[group]=dict(samples=len(members),pairs_verified=len(raw),compared_overlap_counts_exact=True,
              median_raw_P0=m,largest_raw_P0_error=raw_error,largest_normalized_P0_error=norm_error)
    return dict(status="PASS",independent_source="Original ASCII EIGENSTRAT genotype matrix from OMIX007494. Sample masks computed with integer bit operations on each assay call before any PLINK recoding.",
                original_sex_chromosome_markers=int(np.count_nonzero(~autosomal)),
                sex_chromosome_nonmissing_calls=int(np.count_nonzero(g[~autosomal,:-1]!=ord("9"))),groups=output)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("output",type=Path);p.add_argument("--omix",type=Path,default=OMIX)
    a=p.parse_args();r=check(a.root,a.omix)
    with a.output.open("x") as out:json.dump(r,out,indent=2);out.write("\n")
