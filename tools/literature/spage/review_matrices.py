"""Build normalized mouse spatial/RNA panels using SpaGE's published preprocessing rules."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
from scipy.io import mmread

PAIRS = {"osmFISH_Zeisel": ("osmFISH", "Zeisel"), "osmFISH_AllenSSp": ("osmFISH", "AllenSSp"),
         "osmFISH_AllenVISp": ("osmFISH", "AllenVISp"), "STARmap_AllenVISp": ("STARmap","AllenVISp"),
         "MERFISH_Moffit": ("MERFISH","Moffit"), "seqFISH_AllenVISp": ("seqFISH","AllenVISp")}


def take(axis, maximum):
    return np.arange(len(axis)) if len(axis)<=maximum else np.linspace(0,len(axis)-1,maximum,dtype=int)


def normalize(frame, target):
    totals=frame.sum(axis=1)
    assert (totals>0).all()
    return np.log1p(frame.div(totals,axis=0)*target)


def build(archive,root):
    digest=hashlib.md5()
    with archive.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):digest.update(block)
    assert digest.hexdigest()=="891426762915829766dfafd341bf13c3"
    folder=root/"panels";folder.mkdir(exist_ok=True);spatial={};details={};sources={}
    with zipfile.ZipFile(archive) as z:
        def member(suffix):
            choices=[n for n in z.namelist() if n.endswith("/"+suffix)]
            assert len(choices)==1,suffix
            return z.open(choices[0])
        def table(suffix,**kw):
            with member(suffix) as r:return pd.read_csv(r,**kw)
        for name,suffix in [("osmFISH","osmFISH_Cortex_scvi.csv"),("STARmap","STARmap_data_scvi.csv"),("MERFISH","MERFISH_data_scvi.csv"),("seqFISH","cortex_svz_counts.csv")]:
            raw=table(suffix,index_col=None if name=="seqFISH" else 0)
            if name=="seqFISH":
                meta=table("cortex_svz_cellcentroids.csv")
                assert len(meta)==len(raw)
                raw=raw.loc[np.asarray(meta.Region=="Cortex")]
            target=float(raw.sum(axis=1).median())
            shape=raw.shape
            if name=="osmFISH":assert shape==(3405,33)
            raw=raw.iloc[take(raw.index,3405 if name=="osmFISH" else 512)]
            comp=normalize(raw,target)
            comp.index=[name+":"+str(x) for x in raw.index]
            spatial[name]=comp
            details[name]=dict(source=suffix,full_cells=shape[0],full_genes=shape[1],retained_cells=len(raw),spatial_library_target=target)
        # Freeze candidate features before reading the reference or observing held-out performance.
        features={name:list(s.columns[take(s.columns,220)]) if name=="seqFISH" else list(s.columns) for name,s in spatial.items()}
        wanted=set().union(*features.values())
        for name in ["AllenSSp","AllenVISp"]:
            is_visp=name=="AllenVISp"
            suffix="mouse_VISp_2018-06-14_exon-matrix.csv" if is_visp else "SSp_exons_matrix.csv"
            meta=table("mouse_VISp_2018-06-14_samples-columns.csv" if is_visp else "AllenSSp_metadata.csv")
            keep=np.asarray(~meta["class"].isin(["No Class","Low Quality"]) if is_visp else meta.class_label!="Exclude")
            gene_symbols=table("mouse_VISp_2018-06-14_genes-rows.csv").gene_symbol if is_visp else None
            totals=np.zeros(keep.sum()); genes={}
            with member(suffix) as f:
                header=next(csv.reader([f.readline().decode().strip()]))[1:]
                assert len(header)==len(keep) and list(meta.iloc[:,0].astype(str))==header
                for idx,line in enumerate(f):
                    key,_,numbers=line.partition(b",")
                    gene=str(gene_symbols.iloc[idx]) if is_visp else key.decode().strip('"')
                    counts=np.fromstring(numbers,dtype=float,sep=",")
                    assert len(counts)==len(header)
                    if np.count_nonzero(counts)<10:continue
                    counts=counts[keep];totals+=counts
                    if gene in wanted:
                        assert gene not in genes
                        genes[gene]=counts
            assert (totals>0).all()
            sources[name]=np.log1p(pd.DataFrame(genes,index=np.asarray(header)[keep]).div(totals,axis=0)*1e6)
        # The distributed count file is already restricted to the authors' Zeisel cortex cells.
        zeisel=table("RNA_Cortex_scvi.csv",index_col=0)
        zeisel=zeisel.loc[:,(zeisel>0).sum(axis=0)>=10]
        totals=zeisel.sum(axis=1)
        sources["Zeisel"]=np.log1p(zeisel.loc[:,zeisel.columns.isin(wanted)].div(totals,axis=0)*1e6)
        del zeisel
        with member("GSE113576/matrix.mtx") as inp: counts=mmread(inp).tocsr()
        genes=table("GSE113576/genes.tsv",sep="\t",header=None).iloc[:,1].to_numpy()
        ids=table("GSE113576/barcodes.tsv",sep="\t",header=None).iloc[:,0].to_numpy()
        subset=np.asarray(counts.getnnz(axis=1))>=10
        counts=counts[subset]; genes=genes[subset]
        tot=np.asarray(counts.sum(axis=0)).ravel()
        selected=np.asarray([g in features["MERFISH"] for g in genes])
        assert len(set(genes[selected]))==int(selected.sum()) and (tot>0).all()
        sources["Moffit"]=np.log1p(pd.DataFrame(counts[selected].T.toarray(),columns=genes[selected],index=ids).div(tot,axis=0)*1e6)
    for pair,(assay,reference) in PAIRS.items():
        out=folder/pair;out.mkdir(exist_ok=True)
        sp=spatial[assay];rna=sources[reference];ref_count=len(rna)
        if assay!="osmFISH":rna=rna.iloc[take(rna.index,768)]
        genes=sorted(set(features[assay])&set(rna.columns))
        varying=[g for g in genes if sp[g].nunique()>1 and rna[g].nunique()>1]
        targets=varying if assay=="osmFISH" else list(np.asarray(varying)[take(varying,17)])
        for matrix,name in [(sp,"spatial"),(rna,"rna")]:
            matrix.loc[:,varying].to_csv(out/(name+".tsv.gz"),sep="\t",index_label="cell_id",compression={"method":"gzip","mtime":0})
        (out/"targets.txt").write_text("\n".join(targets)+"\n")
        d=dict(pair=pair,assay=details[assay],reference=reference,full_reference_cells=ref_count,used_reference_cells=len(rna),
               shared_candidate_genes=len(genes),usable_genes=len(varying),held_out_genes=len(targets),nonvarying_excluded=sorted(set(genes)-set(varying)),
               candidate_genes_sampled=assay=="seqFISH",scope="complete paper-sized axes" if assay=="osmFISH" else "bounded systematic sampling before validation")
        (out/"design.json").write_text(json.dumps(d,indent=2)+"\n")
        print(pair,len(sp),len(rna),len(varying),len(targets),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("archive",type=Path);p.add_argument("root",type=Path);a=p.parse_args()
    build(a.archive,a.root)
