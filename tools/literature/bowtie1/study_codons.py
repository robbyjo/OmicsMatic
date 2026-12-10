"""Compare single-lane unique footprint placements against the authors’ published two-lane WT2 codon table."""
import argparse
from array import array
from collections import Counter
import gzip
import itertools
import json
import math
from pathlib import Path

def pearson(x,y):
    n=len(x)
    sx,sy=sum(x),sum(y)
    xy=sum(a*b for a,b in zip(x,y))
    xx=sum(a*a for a in x)
    yy=sum(b*b for b in y)
    return (n*xy-sx*sy)/math.sqrt((n*xx-sx*sx)*(n*yy-sy*sy))

def ranks(data):
    out=[None]*len(data)
    ordered=sorted(range(len(data)),key=data.__getitem__)
    offset=0
    for _,block in itertools.groupby(ordered,key=data.__getitem__):
        ids=list(block)
        value=offset+(len(ids)+1)/2
        for i in ids:out[i]=value
        offset+=len(ids)
    return out

def assess(stage):
    deposit=array("I")
    starts={}
    per_gene=[]
    with gzip.open(stage/"refs/GSM8196128_WT2_A.codon.txt.gz","rb") as stream:
        for tx,rows in itertools.groupby(stream,lambda x:x.partition(b"\t")[0]):
            base=len(deposit)
            for i,line in enumerate(rows):
                _,position,_,raw=line.rstrip().split(b"\t")
                assert float(position)==i-7
                count=float(raw)
                assert count>=0 and count.is_integer()
                deposit.append(int(count))
            starts[tx]=(base,len(deposit)-base,len(per_gene))
            per_gene.append(sum(deposit[base:]))
    assert len(starts)==20145 and len(deposit)==8566039 and sum(deposit)==10193375
    offsets=(11,12)
    coded={o:array("I",[0])*len(deposit) for o in offsets}
    outside=Counter()
    selected=Counter()
    all_genes=Counter()
    lengths=Counter()
    mismatches=Counter()
    with (stage/"direct/transcript.sam").open("rb") as stream:
        for line in stream:
            if line.startswith(b"@"):continue
            r=line.rstrip().split(b"\t")
            n=len(r[9])
            assert r[1]==b"0" and r[5]==str(n).encode()+b"M"
            lengths[n]+=1
            mismatches[int(next(x[5:] for x in r[11:] if x.startswith(b"NM:i:")))]+=1
            base,codons,index=starts[r[2]]
            all_genes[index]+=1
            if 27<=n<=31:
                selected[index]+=1
                for o in offsets:
                    codon=(int(r[3])-1+o+3)//3
                    if codon<codons:coded[o][base+codon]+=1
                    else:outside[o]+=1
    def correlate_genes(counts):
        x=[counts[i] for i in range(len(per_gene))]
        return dict(pearson=pearson(x,per_gene),spearman=pearson(ranks(x),ranks(per_gene)),genes_with_observed_footprints=sum(i>0 for i in x))
    by_offset={}
    for o,arr in coded.items():
        count=sum(arr)
        assert count+outside[o]==sum(selected.values())
        supported=sum(v for u,v in zip(deposit,arr) if u>0)
        by_offset[o]=dict(codon_pearson=pearson(arr,deposit),unique_codon_cells_hit=sum(x>0 for x in arr),reads_within_reference=count,
                          reads_outside_reference=outside[o],reads_on_nonzero_published_codons=supported,
                          fraction_on_nonzero_published_codons=supported/count)
    return dict(status="PASS",archive_run="SRR28617935",all_run_records=41341666,reference_GEO_sample="GSM8196128",
                other_technical_lane="SRR28617934",other_lane_input_reads=69479410,biological_comparison_complete_sample=False,
                published_reference_codon_cells=len(deposit),published_total_counts=sum(deposit),published_transcripts=len(starts),
                observed_all_length_unique=sum(lengths.values()),observed_length_histogram=dict(sorted(lengths.items())),
                observed_mismatch_histogram=dict(sorted(mismatches.items())),all_lengths_gene_concordance=correlate_genes(all_genes),
                selected_27_31_reads=sum(selected.values()),selected_27_31_gene_concordance=correlate_genes(selected),
                offset_sensitivity=by_offset,notes="The two fixed 5-prime P-site offsets occur in the paper's four other WT selective-profiling libraries. This declared sensitivity places A sites three bases downstream. Neither run-specific original offsets nor its per-read BAM were released. Correlations use all released gene/codon cells, including zero counts.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    args=p.parse_args()
    (args.stage/"STUDY-CODONS.json").write_text(json.dumps(assess(args.stage),indent=2)+"\n")
