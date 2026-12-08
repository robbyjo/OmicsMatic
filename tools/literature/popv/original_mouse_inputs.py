"""Build matched endogenous-gene cortex reference and hippocampus query from the released mouse atlas."""
import gzip
from pathlib import Path
import subprocess
import sys
import anndata
import numpy as np
import pandas as pd
from scipy import sparse

d=Path(sys.argv[1])
if not (d/"cells.tsv").exists():
    code='x<-readRDS(commandArgs(TRUE)[1]); write.table(as.data.frame(x),commandArgs(TRUE)[2],sep="\\t",row.names=FALSE,quote=FALSE)'
    subprocess.run(["Rscript","--vanilla","-e",code,d/"coldata.rds",d/"cells.tsv"],check=True)
cells=pd.read_csv(d/"cells.tsv",sep="\t",index_col="cell_id")
mapping={"interneurons":"interneuron","oligodendrocytes":"oligodendrocyte","microglia":"microglial cell",
         "pyramidal SS":"pyramidal neuron","pyramidal CA1":"pyramidal neuron"}
cells["cell_type"]=cells.level1class.map(mapping)
# Prespecified deterministic per-class cap; no selection on expression or model outputs.
groups={}
for kind,region,cap in [("reference","sscortex",80),("query","ca1hippocampus",40)]:
    block=cells[cells.tissue.eq(region)].dropna(subset=["cell_type"]).sort_index()
    groups[kind]=block.groupby("cell_type",sort=True).head(cap)
selected=pd.concat(list(groups.values()))
with gzip.open(d/"GSE60361_C1-3005-Expression.txt.gz","rt") as handle:
    col=handle.readline().strip().split("\t")[1:]
    assert len(col)==len(set(col)) and set(col)==set(cells.index)
    idx=np.array([col.index(key) for key in selected.index])
    genes=[]
    values=[]
    for line in handle:
        name,numbers=line.rstrip().split("\t",1)
        counts=np.fromstring(numbers,sep="\t",dtype=np.int32)
        assert len(counts)==len(col)
        genes.append(name)
        values.append(counts[idx])
matrix=sparse.csr_matrix(np.array(values,dtype=np.float32).T)
symbols=pd.Index(genes)
unique=~symbols.duplicated(keep=False)
print("Removed all",int((~unique).sum()),"rows belonging to repeated feature identifiers.")
matrix=matrix[:,unique]
genes=symbols[unique]
all_cells=anndata.AnnData(matrix,obs=selected[["tissue","cell_type"]].copy(),
                         var=pd.DataFrame(index=pd.Index(genes)),dtype=np.float32)
for kind,block in groups.items():
    part=all_cells[block.index,:].copy()
    if kind=="query":
        part.obs["cell_type"].to_csv(d/"mouse-query-truth.tsv",sep="\t",index_label="cell_id")
        del part.obs["cell_type"]
    part.write_h5ad(d/("mouse-"+kind+".h5ad"),compression="gzip")
print("Reference and held-out query cells:",len(groups["reference"]),len(groups["query"]),"across",len(genes),"measured genes.")
