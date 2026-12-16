"""Prepare a bounded R021 osteogenic-lineage and Boer knee OA control from pinned public sources."""
import argparse
import csv
import gzip
import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
from pyliftover import LiftOver
from scipy import io, sparse


def writer(path, columns):
    handle = gzip.open(path, "wt", newline="") if path.suffix == ".gz" else path.open("w", newline="")
    table = csv.writer(handle, delimiter="\t", lineterminator="\n")
    table.writerow(columns)
    return handle, table


def expression(inputs, out):
    annot = json.loads((inputs / "ensembl-chr22.json").read_bytes())
    genes = {r["id"]: r for r in annot if r["feature_type"] == "gene" and r.get("external_name")}
    starts = {}
    for tx in annot:
        if tx["feature_type"] != "transcript" or tx.get("Parent") not in genes:
            continue
        gene = genes[tx["Parent"]]
        is_plus = gene["strand"] > 0
        tss = tx["start" if is_plus else "end"]
        name = gene["external_name"]
        starts[name] = (min if is_plus else max)(starts.get(name,tss),tss)
    # Every primary 50-kb control window is completely covered by the deposited one-Mb panel.
    with h5py.File(inputs / "OsteoLineage_IM_website.h5ad") as a:
        dim = tuple(a["X"].attrs["shape"])
        ids = a["var/_index"].asstr()[:]
        indices = [i for i,g in enumerate(ids) if 30_050_001 <= starts.get(g,0) <= 30_950_000]
        features = ids[indices]
        m = sparse.csr_matrix((a["X/data"][:],a["X/indices"][:],a["X/indptr"][:]),shape=dim)
        m = m[:,indices].astype(np.float64).tocsr()
        cell_ids = a["obs/_index"].asstr()[:]
        names = a["obs/celltype/categories"].asstr()[:]
        labels = names[a["obs/celltype/codes"][:]]
    assert len(set(cell_ids)) == len(cell_ids) and np.all(np.isfinite(m.data)) and np.all(m.data >= 0)
    with (out / "features.txt").open("w") as f:
        f.writelines(g + "\n" for g in features)
    with gzip.open(out / "expression.mtx.gz","wb") as f: io.mmwrite(f,m.transpose().tocoo(),precision=17)
    h,w = writer(out / "cells.tsv.gz",["cell_id","cell_type"])
    with h: w.writerows(zip(cell_ids,labels))
    h,w = writer(out / "tss-input.tsv",["feature","chrom","tss"])
    with h: w.writerows((g,22,starts[g]) for g in features)
    levels = sorted(set(labels))
    seen = np.asarray((m > 0).sum(axis=0)).ravel()
    distinct = set()
    means = np.column_stack([np.asarray(m[labels == group].mean(axis=0)).ravel() for group in levels])
    h,w = writer(out / "independent-features.tsv",["feature",*levels,"baseline"])
    with h:
        for i in sorted(range(len(features)),key=lambda j: starts[features[j]]):
            t = starts[features[i]]
            if seen[i] >= 200 and t not in distinct:
                w.writerow([features[i],*means[i],np.mean(means[i])])
                distinct.add(t)
    return dict(cells=int(m.shape[0]),matched_genes=int(m.shape[1]),selected_genes=len(distinct),groups=levels)


def reference(inputs,out):
    source = inputs / "published.vcf.gz"
    panel = {}
    with (inputs / "pedpop.txt").open() as f:
        next(f)
        for s in f:
            family,sample,father,mother,sex,pop,superpop = s.split()
            if father == "0" and mother == "0" and superpop == "EUR":panel[sample] = pop
    ordered = subprocess.check_output(["bcftools","query","-l",source],text=True).splitlines()
    samples = [s for s in ordered if s in panel][:96]
    assert len(samples) == 96
    (out / "samples.txt").write_text("\n".join(samples)+"\n")
    cmd = ["bcftools","query","-S",str(out/"samples.txt"),"-f","%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT[\\t%GT]\\n",str(source)]
    h,w = writer(out/"dosages.tsv.gz",["chrom","pos","variant",*samples])
    bins, selected, alleles = set(),0,{}
    with subprocess.Popen(cmd,text=True,stdout=subprocess.PIPE) as process, h:
        for line in process.stdout:
            chrom,pos,name,ref,alt,*gt = line.rstrip("\n").split("\t")
            pos = int(pos)
            if len(ref)!=1 or len(alt)!=1 or (pos-30_000_001)//2000 in bins: continue
            if any(v not in {"0|0","0|1","1|0","1|1","0/0","0/1","1/0","1/1"} for v in gt):continue
            ds = [int(v[0])+int(v[2]) for v in gt]
            if not 0.05 <= sum(ds)/(2*len(ds)) <= 0.95:continue
            bins.add((pos-30_000_001)//2000)
            w.writerow([22,pos,name if name!="." else f"22:{pos}:{ref}:{alt}",*ds])
            alleles[pos] = sorted([ref,alt])
            selected += 1
        if process.wait():raise RuntimeError("bcftools query failed")
    return selected,alleles

def associations(inputs,out,panel):
    lift = LiftOver(str(inputs/"hg19ToHg38.over.chain.gz"))
    annotations = []
    stats = dict(scanned=0,regional_grch37=0,unique_lift_grch38=0,usable_stats=0,panel_coordinate_matches=0,allele_matches=0)
    with gzip.open(inputs/"Boer-knee-full.gz","rt") as f:
        table = csv.DictReader(f,delimiter="\t")
        for row in table:
            stats["scanned"] += 1
            if row["Chromosome"]!="22":continue
            pos = int(row["Position"])
            if not 28_000_000 <= pos <= 35_000_000:continue
            stats["regional_grch37"] += 1
            hits = lift.convert_coordinate("chr22",pos-1)
            if len(hits)!=1 or hits[0][0]!="chr22" or hits[0][2]!="+":continue
            p38 = hits[0][1]+1
            if not 30_000_001 <= p38 <= 31_000_000:continue
            stats["unique_lift_grch38"] += 1
            beta,p = float(row["EffectSize.Beta"]),float(row["Pvalue"])
            if not np.isfinite(beta) or beta==0 or not 0<p<1:continue
            stats["usable_stats"] += 1
            if p38 in panel:
                stats["panel_coordinate_matches"] += 1
                if sorted([row["EffectAllele"].upper(),row["AlternateAllele"].upper()])==panel[p38]:
                    stats["allele_matches"] += 1
            annotations.append((22,p38,row["SNPID"],beta,p,row["AlternateAllele"].upper(),row["EffectAllele"].upper()))
    h,w = writer(out/"gwas.tsv.gz",["chrom","pos","variant","beta","p","other_allele","effect_allele"])
    with h:w.writerows(sorted(annotations,key=lambda v:v[1]))
    return stats


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    x=expression(a.inputs,a.output)
    n,panel=reference(a.inputs,a.output)
    receipt={"atlas":x,"reference_variants":n,"reference_samples":96,"GWAS":associations(a.inputs,a.output,panel)}
    (a.output/"selection.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))
