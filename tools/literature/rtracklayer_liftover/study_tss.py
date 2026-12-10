"""Check an explicit ±250 kb gene-TSS interpretation on all chr22 BLUEPRINT associations."""
import argparse
import collections
import csv
import gzip
import json
import re
from pathlib import Path

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",type=Path,required=True)
    ap.add_argument("--qualified",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    tids={}
    with (a.stage/"panel/points.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["chrom"]=="chr22": tids[r["id"]]=int(r["start"])
    maps=collections.defaultdict(list)
    with (a.qualified/"points-direct162/ranges.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["id"] in tids:
                maps[tids[r["id"]]].append((r["chrom"],int(r["start"])))
    gene_tss=collections.defaultdict(set)
    with gzip.open(a.stage/"raw/Homo_sapiens.GRCh38.110.gtf.gz","rt") as f:
        for line in f:
            if line.startswith("#"): continue
            chrom,_,kind,start,end,_,strand,_,attrs=line.rstrip().split("\t")
            if kind!="gene" or strand not in "+-":continue
            ident=re.search(r'(?:^|; )gene_id "([^"]+)"',attrs).group(1)
            gene_tss[ident].add(("chr"+chrom,int(start if strand=="+" else end)))
    results={}
    for cell in ("mono","neut","tcel"):
        counts=collections.Counter()
        kept=set()
        for_gene=set()
        with gzip.open(a.stage/"raw"/(cell+"_psi_peer_10_all_summary.txt.gz"),"rb") as f:
            for line in f:
                if not line.startswith(b"22:"):continue
                locus,rsid,event,left=line.split(None,3)
                pos=int(locus.split(b"_",1)[0][3:])
                gene=event.split(b".",1)[0].decode()
                targets=gene_tss.get(gene,set())
                hits=maps.get(pos,[])
                counts["source_chr22_associations"]+=1
                if len(hits)!=1: label="unmapped_or_multiple_chain_hits"
                elif not targets: label="absent_Ensembl110_gene"
                elif len(targets)!=1:label="ambiguous_gene_location"
                else:
                    target=next(iter(targets))
                    if target[0]!=hits[0][0]: label="different_chromosome"
                    elif abs(target[1]-hits[0][1])<=250000:
                        label="within_250kb"
                        kept.add((rsid,gene)); for_gene.add(gene)
                    else: label="outside_250kb"
                counts[label]+=1
        counts["retained_unique_gene_rsid_pairs"]=len(kept)
        counts["retained_gene_ids"]=len(for_gene)
        results[cell]=counts
    a.out.write_text(json.dumps({"assessment":"All measured chromosome-22 association rows. Stable Ensembl gene from the archived BLUEPRINT phenotype key, one uniquely mapped SNP anchor, one strand-aware Ensembl 110 GRCh38 gene boundary TSS; ±250,000 inclusive. Aggregate sensitivity, not the unreleased P201 preprocessing.","cells":results},indent=2)+"\n")

if __name__=="__main__":
    main()
