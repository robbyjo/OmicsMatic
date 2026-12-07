"""Independently join every P141 gene and variant summary and audit the 100 archived traits."""
import argparse
from collections import Counter, defaultdict
import csv
import io
import json
import math
from pathlib import Path
import re
import statistics
import zipfile

SENTINELS={"lof_UR","mis_UR","syn_UR"}
LIPIDS=("30760","30780","30870")


def read(root,table,kind):
    zipname="RareEffect_h2.zip" if table=="h2" else "RareEffect_effect_size.zip"
    member=f"RareEffect_{table}_{kind}.txt"
    with zipfile.ZipFile(root/zipname) as z, z.open(member) as f:
        yield from csv.DictReader(io.TextIOWrapper(f),delimiter="\t")


def output(path,rows):
    with path.open("w") as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def independent(root):
    receipts={}
    traits=[]
    genes=[]
    seen_phenos=set()
    derived=root/"audit"
    derived.mkdir(exist_ok=True)
    for kind in ("binary","continuous"):
        h={}
        counts=defaultdict(Counter)
        raw_by=defaultdict(list)
        for row in read(root,"h2",kind):
            key=(row["pheno"],row["gene"])
            assert key not in h
            vals={k:float(row[k]) for k in ("LoF","mis","syn","signed_h2")}
            assert all(math.isfinite(v) for v in vals.values()) and all(vals[k]>=0 for k in ["LoF","mis","syn"])
            h[key]=vals
        refs=set()
        all_variants=set()
        pevs=[]
        betas=[]
        effects_by_gene=defaultdict(list)
        for r in read(root,"variant_effect",kind):
            key=(r["pheno"],r["gene"]);id_=r["variant"]
            assert key in h and (*key,id_) not in refs
            refs.add((*key,id_));all_variants.add(id_)
            beta,pev=float(r["beta"]),float(r["PEV"])
            assert math.isfinite(beta) and math.isfinite(pev) and pev>=0
            counts[key]["variants"]+=1
            if id_ in SENTINELS:counts[key][id_]+=1
            else:
                assert re.fullmatch(r"[^:]+:[0-9]+:[^:]+:[^:]+",id_)
                counts[key]["coordinate"]+=1
            counts[key]["beta_positive" if beta>0 else "beta_negative" if beta<0 else "beta_zero"]+=1
            effects_by_gene[key].append((id_,beta,pev))
            betas.append(beta);pevs.append(pev)
        assert set(counts)==set(h)
        ps=sorted({p for p,g in h})
        assert not seen_phenos.intersection(ps)
        seen_phenos.update(ps)
        deltas=[]
        for (p,g),vals in sorted(h.items()):
            c=counts[p,g]
            total=math.fsum(vals[k] for k in ["LoF","mis","syn"])
            diff=abs(total-abs(vals["signed_h2"]))
            deltas.append(diff)
            effects=effects_by_gene[p,g]
            genes.append(dict(phenotype_type=kind,pheno=p,gene=g,**vals,component_sum=total,
                delta=diff,variant_rows=c["variants"],coordinate_rows=c["coordinate"],lof_UR=c["lof_UR"],mis_UR=c["mis_UR"],syn_UR=c["syn_UR"],
                beta_positive=c["beta_positive"],beta_negative=c["beta_negative"],beta_zero=c["beta_zero"],min_beta=min(x[1] for x in effects),
                max_beta=max(x[1] for x in effects),min_pev=min(x[2] for x in effects),max_pev=max(x[2] for x in effects)))
        for p in ps:
            records=[g for g in genes if g["phenotype_type"]==kind and g["pheno"]==p]
            traits.append(dict(phenotype_type=kind,pheno=p,gene_rows=len(records),
                variant_rows=sum(x["variant_rows"] for x in records),coordinate_rows=sum(x["coordinate_rows"] for x in records),
                positive_genes=sum(x["signed_h2"]>0 for x in records),negative_genes=sum(x["signed_h2"]<0 for x in records),
                zero_genes=sum(x["signed_h2"]==0 for x in records),zero_betas=sum(x["beta_zero"] for x in records),
                lof_UR=sum(x["lof_UR"] for x in records),mis_UR=sum(x["mis_UR"] for x in records),syn_UR=sum(x["syn_UR"] for x in records)))
        class_totals=Counter()
        for c in counts.values():class_totals.update(c)
        grouped=[r["gene_rows"] for r in traits if r["phenotype_type"]==kind]
        receipts[kind]=dict(phenotypes=len(ps),trait_gene_rows=len(h),unique_gene_symbols=len({g for p,g in h}),
            unique_coordinate_markers=len(all_variants-SENTINELS),join_complete=True,
            unique_keys=len(refs),**class_totals,min_genes_per_trait=min(grouped),max_genes_per_trait=max(grouped),
            traits_with_fewer_than_ten_genes={r["pheno"]:r["gene_rows"] for r in traits if r["phenotype_type"]==kind and r["gene_rows"]<10},
            positive_signed_h2=sum(v["signed_h2"]>0 for v in h.values()),negative_signed_h2=sum(v["signed_h2"]<0 for v in h.values()),
            zero_signed_h2=sum(v["signed_h2"]==0 for v in h.values()),max_h2_component_sum_difference=max(deltas),
            positive_pev=sum(p>0 for p in pevs),beta_range=[min(betas),max(betas)],pev_range=[min(pevs),max(pevs)])
    assert len(traits)==100 and len(genes)==3034 and sum(v["unique_keys"] for v in receipts.values())==407378
    output(derived/"reference-genes.tsv",genes)
    output(derived/"reference-traits.tsv",traits)
    result=dict(status="PASS",source="Zenodo record 20935280 (CC BY 4.0); trait IDs are strings and the three *_UR values are collapsed category effects.",
                by_phenotype_type=receipts,traits=len(traits),trait_gene_rows=len(genes),
                total_effects=sum(v["unique_keys"] for v in receipts.values()),
                limitation="The archive provides normalized aggregate effect/PEV and gene h2 tables. Variant MAF, individual variant functional class, study genotypes, phenotypes, individual PRS and the full testing universe are unavailable.")
    (root/"STUDY-SUMMARIES.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    independent(p.parse_args().root)
