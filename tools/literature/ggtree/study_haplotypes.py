"""Prepare a study-overlap MUC5B tree from the public Locityper v3 HPRC allele database."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import edlib
import numpy as np
import openpyxl
from scipy.cluster.hierarchy import linkage, to_tree


def exact_pair(pair):
    a,b=pair
    distance=edlib.align(a,b,mode="NW",task="distance")["editDistance"]
    if distance<0:
        raise ValueError("Global edit distance failed")
    return distance


def table(path,rows):
    with path.open("w",newline="") as stream:
        csv.writer(stream,delimiter="\t",lineterminator="\n").writerows(rows)


def prepare(refs,work,threads):
    seq={}
    with gzip.open(refs/"Locityper-MUC5B-haplotypes.fa.gz","rt") as stream:
        for header,lines in itertools.groupby(stream,lambda s:s.startswith(">")):
            if header:
                entries=list(lines)
                assert len(entries)==1
                name=entries[0][1:].strip().split()[0]
            else:
                assert name not in seq
                seq[name]="".join(s.strip().upper() for s in lines)
    source=list(openpyxl.load_workbook(refs/"P235-supplement.xlsx",read_only=True,data_only=True)["S1"].values)
    info={v[2]:(v[7],v[8]) for v in source if v[0]=="human"}
    db_unique=len(seq)
    groups=[]
    for line in (refs/"Locityper-MUC5B-discarded_haplotypes.txt").read_text().splitlines():
        source_id,aliases=line.split(" = ")
        for alias in aliases.split(", "):
            assert alias not in seq
            seq[alias]=seq[source_id]
            groups.append((source_id,alias))
    seq={a:v for a,v in seq.items() if a.rsplit(".",1)[0] in info}
    names=sorted(seq)
    # Compute each distinct sequence comparison once. All labeled haplotypes,
    # including released aliases with identical sequence, remain tips.
    unique=sorted(set(seq.values()))
    idx={a:i for i,a in enumerate(unique)}
    pairs=list(itertools.combinations(range(len(unique)),2))
    with ProcessPoolExecutor(max_workers=threads) as pool:
        edits=list(pool.map(exact_pair,((unique[i],unique[j]) for i,j in pairs),chunksize=12))
    D=np.zeros((len(unique),len(unique)),dtype="int32")
    for (i,j),d in zip(pairs,edits,strict=True):
        D[i,j]=D[j,i]=d
    pairs2=list(itertools.combinations(names,2))
    dis=[int(D[idx[seq[a]],idx[seq[b]]])/max(len(seq[a]),len(seq[b])) for a,b in pairs2]
    tree=to_tree(linkage(dis,method="average"))
    def newick(n,parent_height):
        h=n.dist/2
        label=names[n.id] if n.is_leaf() else "("+newick(n.left,h)+","+newick(n.right,h)+")"
        return label if parent_height is None else label+":"+format(max(0,parent_height-h),".17g")
    work.mkdir(parents=True,exist_ok=True)
    (work/"tree.nwk").write_text(newick(tree,None)+";\n")
    table(work/"metadata.tsv",[["label","display","group"]]+[[n,n,info[n.rsplit(".",1)[0]][0]] for n in names])
    # The heatmap records GC fraction (same scale as relative length difference)
    # and divergence from GRCh38 is deliberately omitted since GRCh38 is not a study donor.
    table(work/"heatmap.tsv",[["label","GC_fraction","relative_length_to_longest"]]+
          [[n,(seq[n].count("G")+seq[n].count("C"))/len(seq[n]),len(seq[n])/max(map(len,unique))] for n in names])
    table(work/"distances.tsv",[["first","second","global_edit_count","normalized_distance"]]+[
          [a,b,int(D[idx[seq[a]],idx[seq[b]]]),d] for (a,b),d in zip(pairs2,dis,strict=True)])
    return {"source":"Coauthor's Locityper database v3, released after P235, DOI 10.5281/zenodo.14861498",
            "reference_bed":(refs/"Locityper-MUC5B-ref.bed").read_text().strip(),
            "database_unique_sequences_including_reference_assemblies":db_unique,"table_S1_hprc_donors":len(info),
            "study_donors":len({n.rsplit('.',1)[0] for n in names}),"study_haplotypes":len(names),
            "distinct_study_sequences":len(unique),"recovered_identical_sequence_aliases":len(groups),
            "superpopulations":len({info[n.rsplit('.',1)[0]][0] for n in names}),
            "sequence_lengths_bp":[min(map(len,unique)),max(map(len,unique))],
            "exact_unique_sequence_pairs":len(edits),"labeled_haplotype_pairs":len(dis),"zero_distance_pairs":dis.count(0),
            "maximum_edit_count":max(edits),"tree_sha256":hashlib.sha256((work/"tree.nwk").read_bytes()).hexdigest(),
            "tree_method":"Average linkage on full-locus global edit distance divided by the longer allele length, with UPGMA node height half merge distance. Zero-distance aliases retained.",
            "historical_original_iqtree":False}


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for k in ("refs","work","out"):a.add_argument("--"+k,type=Path,required=True)
    a.add_argument("--threads",type=int,default=4)
    args=a.parse_args()
    args.out.write_text(json.dumps(prepare(args.refs,args.work,args.threads),indent=2)+"\n")
