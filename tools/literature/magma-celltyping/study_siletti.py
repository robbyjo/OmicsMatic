"""Recreate pooled non-neuronal Siletti supercluster expression and prepare MAGMA covariates with Java."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import h5py
import numpy as np
from openpyxl import load_workbook


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("refs","paper","gene-map","jar","work","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();w=a.work.resolve();w.mkdir(parents=True,exist_ok=True)
    with a.paper.open() as f:
        types=[r['cell_type'] for r in csv.DictReader(f,delimiter="\t") if r['dataset']=='Siletti et al.' and r['region']=='NonNeuronal' and r['factor']=='SB']
    if len(types)!=10 or len(set(types))!=10:raise ValueError("Incomplete published superclusters")
    wb=load_workbook(a.refs/"cluster_annotation.xlsx",read_only=True,data_only=True)
    src=iter(wb.active.values);header=next(src)
    taxonomy={int(r[0]):(r[header.index("Supercluster")],r[header.index("Number of cells")]) for r in src if r[0] is not None}
    with h5py.File(a.refs/"adult_human_20221007_Pool_Clean.agg.loom") as atlas:
        ids=atlas["col_attrs/Clusters"][:]
        sizes=atlas["col_attrs/NCells"][:]
        if not np.array_equal(sizes,[taxonomy[n][1] for n in ids]) or sum(sizes)!=3369219:raise ValueError("Cluster size mismatch")
        names=[taxonomy[n][0] for n in ids]
        weights=np.zeros((len(ids),len(types)));coverage={}
        for j,cell in enumerate(types):
            indices=[i for i,x in enumerate(names) if x==cell]; n=int(sum(sizes[indices]))
            if n==0:raise ValueError(cell)
            weights[indices,j]=sizes[indices]/n
            coverage[cell]=dict(clusters=len(indices),cells=n)
        symbols=atlas["row_attrs/Gene"].asstr()[:];count=Counter(symbols)
        specificity=w/"specificity.tsv";included=0;ambiguous=0;zero=0
        with specificity.open("w") as out:
            out.write("hgnc_symbol\t"+"\t".join(x.replace(" ","_") for x in types)+"\n")
            for start in range(0,len(symbols),512):
                expr=atlas["matrix"][start:start+512]@weights
                for symbol,row in zip(symbols[start:start+512],expr):
                    if not symbol or count[symbol]!=1:
                        ambiguous+=1;continue
                    if (row<0).any() or not np.isfinite(row).all():raise ValueError("Invalid expression")
                    total=row.sum()
                    if total==0:
                        zero+=1;continue
                    out.write(symbol+"\t"+"\t".join(format(v,".17g") for v in row/total)+"\n")
                    included+=1
    native=w/"prepared"
    command=["java","-Xmx2g","-jar",str(a.jar.resolve()),"magma-celltyping","prepare-covariates","--specificity",str(specificity),
             "--gene-map",str(a.gene_map.resolve()),"--out",str(native)]
    subprocess.run(command,check=True)
    def sha(path):
        with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
    cov=native/"gene-covariates.tsv"
    with cov.open() as f:mapped=sum(1 for _ in f)-1
    output=dict(atlas_cells=int(sum(sizes)),atlas_clusters=len(ids),atlas_expression_features=len(symbols),selected_superclusters=coverage,
                selected_cells=sum(x["cells"] for x in coverage.values()),selected_clusters=sum(x["clusters"] for x in coverage.values()),
                included_unique_nonzero_symbols=included,excluded_ambiguous_or_blank_feature_rows=ambiguous,excluded_zero_expression_rows=zero,
                mapped_entrez_genes=mapped,specificity_sha256=sha(specificity),jar_sha256=sha(a.jar),map_sha256=sha(a.gene_map),
                gene_covariates_sha256=sha(cov),sets_sha256=sha(native/"top-decile.sets"))
    a.out.write_text(json.dumps(output,indent=2)+"\n")
if __name__=="__main__":main()
