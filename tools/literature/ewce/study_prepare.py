"""Recover the P035 target genes from typed workbook cells and reconstruct the published Siletti non-neuronal groups."""
import argparse
from collections import Counter, defaultdict
import csv
import datetime
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
from openpyxl import load_workbook


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def targets(book,atlas_map,work,out):
    collected={};groups={};issues=[]
    with out.open("w",newline="") as dst:
        writer=csv.writer(dst,delimiter="\t",lineterminator="\n")
        writer.writerow(["stage","factor","ensembl_id","gene_symbol_as_stored","cell_type_in_xlsx","matching_atlas_symbol","source_records"])
        for stage,num in [("fetal",46),("adult",47)]:
            rows=book[f"Suppl. Table {num}"].iter_rows(min_row=3,values_only=True)
            distinct=Counter();labels=defaultdict(set);source=Counter();literal=Counter()
            for r in rows:
                if r[0] is None:continue
                if r[7] is None or r[6] is None:raise ValueError("Missing gene identity")
                field=r[7];date=isinstance(field,(datetime.date,datetime.datetime))
                gene=field.date().isoformat() if isinstance(field,datetime.datetime) else str(field)
                if not isinstance(field,str) and not date:raise ValueError("Unexpected gene field type")
                item=(r[0],r[6],gene,"date" if date else "text")
                distinct[item]+=1;labels[r[0]].add(gene);source[r[0]]+=1
                if date:literal[item]+=1
            collected[stage]=labels
            for (fac,ens,gene,fmt),n in sorted(distinct.items()):
                writer.writerow([stage,fac,ens,gene,fmt,atlas_map.get(ens,"NA"),n])
            for (fac,ens,gene,fmt),n in sorted(literal.items()):
                issues.append(dict(stage=stage,factor=fac,ensembl=ens,date=gene,atlas=atlas_map.get(ens),records=n))
            groups[stage]=dict(unique_gene_labels=len(set.union(*labels.values())),membership={k:len(v) for k,v in labels.items()},rows=dict(source))
    if groups["adult"]["unique_gene_labels"]!=572 or groups["fetal"]["unique_gene_labels"]!=715:raise ValueError("Paper-wide gene counts differ")
    adult=collected["adult"]
    cases={f"adult_{factor}":s for factor,s in adult.items() if factor in ("F2","F4","Hier","F2_Q","F4_Q")}
    repaired=set(adult["F4"])
    for row in issues:
        if row["stage"]=="adult" and row["factor"]=="F4":
            repaired.remove(row["date"]);repaired.add(row["atlas"])
    cases["adult_F4_ensembl_date_sensitivity"]=repaired
    for factor in ("F2","F4"):
        cases[f"adult_{factor}_minus_Hier_sensitivity"]=adult[factor]-adult["Hier"]
    hits=work/"hits";hits.mkdir(exist_ok=True)
    for case,genes in cases.items():(hits/(case+".txt")).write_text("".join(g+"\n" for g in sorted(genes)))
    return groups,issues,cases


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for opt in ("refs","paper","work","targets","out"):parser.add_argument("--"+opt,type=Path,required=True)
    a=parser.parse_args();a.work.mkdir(exist_ok=True,parents=True)
    book=load_workbook(a.refs/"41586_2025_9820_MOESM3_ESM.xlsx",read_only=True,data_only=True)
    with a.paper.open() as f:
        data=list(csv.DictReader(f,delimiter="\t"))
    ids=[tuple(row[k] for k in ("stage","dataset","region","cell_class","cell_type","factor")) for row in data]
    if len(data)!=210 or len(set(ids))!=len(data) or any(not 0<=float(row["fdr"])<=1 for row in data):
        raise ValueError("Incomplete or invalid original study EWCE table")
    cell_types=[r["cell_type"] for r in data if r["dataset"]=="Siletti et al." and r["region"]=="NonNeuronal" and r["factor"]=="SB"]
    if len(cell_types)!=10 or len(set(cell_types))!=10:raise ValueError("Expected the 10 Table 49 non-neuronal groups")
    taxonomy=load_workbook(a.refs/"cluster_annotation.xlsx",read_only=True,data_only=True)
    rows=iter(taxonomy.active.values);fields=next(rows)
    groups={int(r[0]):(r[fields.index("Supercluster")],int(r[fields.index("Number of cells")])) for r in rows if r[0] is not None}
    with h5py.File(a.refs/"adult_human_20221007_Pool_Clean.agg.loom") as atlas:
        ids=atlas["col_attrs/Clusters"][:];size=atlas["col_attrs/NCells"][:]
        if not np.array_equal(size,[groups[i][1] for i in ids]):raise ValueError("Cluster size mismatch")
        weights=np.zeros((len(ids),len(cell_types)))
        for j,ct in enumerate(cell_types):
            chosen=[i for i,idx in enumerate(ids) if groups[idx][0]==ct]
            weights[chosen,j]=size[chosen]/sum(size[chosen])
        with (a.work/"cell-counts.tsv").open("w") as counts:
            counts.write("cell_type\tcells\n")
            for ct in cell_types:counts.write(ct.replace(" ","_")+"\t"+str(sum(int(size[i]) for i,idx in enumerate(ids) if groups[idx][0]==ct))+"\n")
        symbols=atlas["row_attrs/Gene"].asstr()[:];ens=atlas["row_attrs/Accession"].asstr()[:]
        grouped=defaultdict(set)
        for k,v in zip(ens,symbols):grouped[k.split(".")[0]].add(v)
        atlas_map={k:next(iter(v)) for k,v in grouped.items() if len(v)==1}
        groupinfo,issues,cases=targets(book,atlas_map,a.work,a.targets)
        freq=Counter(symbols);bg=[]
        with (a.work/"mean-expression.tsv").open("w") as means,(a.work/"specificity.tsv").open("w") as spec:
            header="hgnc_symbol\t"+"\t".join(ct.replace(" ","_") for ct in cell_types)+"\n"
            means.write(header);spec.write(header)
            for i in range(0,len(symbols),512):
                mat=atlas["matrix"][i:i+512]@weights
                for gene,row in zip(symbols[i:i+512],mat):
                    if not gene or freq[gene]!=1 or row.sum()==0:continue
                    if not np.isfinite(row).all() or (row<0).any():raise ValueError("Invalid expression")
                    bg.append(gene)
                    means.write(gene+"\t"+"\t".join(format(x,".17g") for x in row)+"\n")
                    spec.write(gene+"\t"+"\t".join(format(x,".17g") for x in row/row.sum())+"\n")
        (a.work/"background.txt").write_text("".join(g+"\n" for g in bg))
        if sha(a.work/"specificity.tsv")!="b47e5f0e50b27b37cb3677a31841b474550f692d36d26c28eacd428cf80b3842":raise ValueError("Siletti specificity differs from the independently verified reconstruction")
    datasets=defaultdict(list)
    for r in data:datasets[(r["stage"],r["dataset"],r["region"])].append(r)
    source_groups=[dict(stage=k[0],dataset=k[1],region=k[2],displayed_tests=len(v),below_0_05=sum(float(r["fdr"])<.05 for r in v)) for k,v in datasets.items()]
    sets={k:dict(requested=len(v),used=len(set(bg)&v),missing=sorted(v-set(bg)),sha256=sha(a.work/"hits"/(k+".txt"))) for k,v in cases.items()}
    record=dict(source_workbook_sha256=sha(a.refs/"41586_2025_9820_MOESM3_ESM.xlsx"),target_genes=groupinfo,date_symbol_rows=issues,
                target_memberships_sha256=sha(a.targets),displayed_ewce_cells=len(data),reported_groups=source_groups,
                sibling_audit_counts=dict(duplicated_keys=0,below_0_05=sum(float(r["fdr"])<.05 for r in data)),
                background_genes=len(bg),background_source="All unambiguous expressed gene symbols in the ten pooled non-neuronal groups",cases=sets,
                specificity_sha256=sha(a.work/"specificity.tsv"),mean_exp_sha256=sha(a.work/"mean-expression.tsv"),background_sha256=sha(a.work/"background.txt"))
    a.out.write_text(json.dumps(record,indent=2)+"\n")
if __name__=="__main__":main()
