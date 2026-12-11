"""Independently reconcile the selected original nuclei, normalized sparse slots and published count tables."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
import anndata as ad
import numpy as np
from scipy.sparse import csr_matrix
from verify_p096_study import Workbook, sha


def verify(a):
    cells={}
    selected=Counter()
    with (a.cohorts/"source-roster.tsv").open() as src:
        for r in csv.DictReader(src,delimiter="\t"):
            identity=r["cell_id"];assert identity not in cells
            cells[identity]=r
            if r["selected"]=="TRUE":selected[r["age"],r["subtype"]]+=1
    counts=next(iter(Workbook(a.counts).sheets.values()))
    original=set()
    for i,r in counts.items():
        if i==1:continue
        original.add(r["A"])
        assert int(r["H"])==selected["Paediatric",r["A"]] and int(r["G"])==selected["Adult",r["A"]]
    assert len(cells)==144438 and len(original)==75
    with a.panels.open() as src:wanted=list(dict.fromkeys(r["gene"] for r in csv.DictReader(src,delimiter="\t")))
    assert len(wanted)==234
    cohorts={}
    for age,label in [("pediatric","Paediatric"),("adult","Adult")]:
        root=a.cohorts/age
        h5=root/"source-rna-data.h5ad"
        x=ad.read_h5ad(h5,backed="r")
        genes=(root/"genes.txt").read_text().splitlines()
        indices=np.memmap(root/"i.i32le",mode="r",dtype="<i4");ptr=np.memmap(root/"p.i32le",mode="r",dtype="<i4");values=np.memmap(root/"x.f64le",mode="r",dtype="<f8")
        assert len(indices)==len(values)==ptr[-1] and list(x.var_names)==genes
        src_ids=[identity for identity,r in cells.items() if r["age"]==label and r["selected"]=="TRUE"]
        assert list(x.obs_names)==src_ids and list(x.obs["MTG_annotation_log_normalised"])==[cells[i]["subtype"] for i in src_ids]
        assert x.shape==(28026,32037) and len(ptr)==x.n_obs+1
        gene_indices=[genes.index(g) for g in wanted]
        exp=root/"published-marker-expression.tsv.gz"
        with gzip.open(exp,"rt") as f:
            reader=csv.reader(f,delimiter="\t");assert next(reader)==["cell_id",*wanted]
            for start in range(0,x.n_obs,256):
                end=min(start+256,x.n_obs);lo=int(ptr[start]);hi=int(ptr[end])
                block=x.X[start:end,:].tocsr()
                assert np.array_equal(block.indptr,ptr[start:end+1]-lo) and np.array_equal(block.indices,indices[lo:hi]) and np.array_equal(block.data,values[lo:hi])
                subset=block[:,gene_indices].toarray()
                for j,identity in enumerate(src_ids[start:end]):
                    row=next(reader);assert row[0]==identity and np.array_equal(np.asarray(row[1:],dtype=np.float64),subset[j,:])
            assert next(reader,None) is None
        x.file.close()
        cohorts[age]=dict(nuclei=len(src_ids),rna_features=len(genes),stored_nonzero_values=len(values),published_genes=len(wanted),
                          exact_dense_marker_values=len(src_ids)*len(wanted),label_table_sha256=sha(root/"labels.tsv"),
                          full_h5ad_sha256=sha(h5),published_gene_expression_sha256=sha(exp))
    with (a.cohorts/"donor-counts.tsv").open() as src:donors=list(csv.DictReader(src,delimiter="\t"))
    assert len(donors)==12 and min(int(x["source_n"]) for x in donors)==4671 and all(x["reconstructed_n"]=="4671" for x in donors)
    return dict(status="PASS",source_accession="GSE280569",object_sha256="8c52d8fb821039a5b1c57371d54ba5ec871412baa9d8fd2630e279bf63618e14",source_assay="RNA",source_slot="data",source_seurat_format="4.0.2",public_tissue="human temporal cortex",original_nuclei=len(cells),original_donors=len(donors),source_donor_minimum=4671,method_text_per_donor=4865,source_script_comment_per_donor=4671,downsampling_seed=1,published_count_cells_compared=150,exact_count_agreement=150,original_historical_barcodes_available=False,missing_published_genes=0,panels_tsv_sha256=sha(a.panels),source_roster_sha256=sha(a.cohorts/"source-roster.tsv"),cohorts=cohorts,verifier_sha256=sha(Path(__file__)))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("cohorts","counts","panels","receipt"):p.add_argument(n,type=Path)
    a=p.parse_args();result=verify(a)
    with a.receipt.open("x",encoding="utf8") as f:json.dump(result,f,indent=2);f.write("\n")
    print(result["exact_count_agreement"],"matched published numbers")
