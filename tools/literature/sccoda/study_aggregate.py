"""Compare original from_scanpy and packaged single-cell aggregation with the three independent P046 worksheets."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import anndata
import numpy as np
import pandas as pd
from sccoda.util.cell_composition_data import from_scanpy


def main(root,jar,out):
    out.mkdir(mode=0o700)
    cells=pd.read_csv(root/"P046-cells.tsv",sep="\t",dtype=str)
    cells.index=pd.Index([str(i+1) for i in range(len(cells))],dtype=str)
    counts=pd.read_csv(root/"P046-all/counts.tsv",sep="\t",index_col="sample_id")
    meta=pd.read_csv(root/"P046-all/covariates.tsv",sep="\t",index_col="sample_id")
    adata=anndata.AnnData(X=np.empty((len(cells),0),dtype=np.float32),obs=cells)
    inferred=from_scanpy(adata,cell_type_identifier="class",sample_identifier="Replicate",covariate_df=meta)
    origin=pd.DataFrame(inferred.X,index=inferred.obs_names,columns=inferred.var_names)
    origin.to_csv(out/"upstream-counts.tsv",sep="\t")
    inferred.obs.to_csv(out/"upstream-covariates.tsv",sep="\t")
    command=["java","-jar",str(jar),"sccoda","aggregate","--cells",str(root/"P046-cells.tsv"),
             "--sample-column","Replicate","--cell-type-column","class","--covariate","Condition","--out",str(out/"packaged")]
    with (out/"packaged.log").open("x") as f:
        subprocess.run(command,check=True,stdout=f,stderr=subprocess.STDOUT)
    got=pd.read_csv(out/"packaged/results/counts.tsv",sep="\t",index_col="sample_id")
    cov=pd.read_csv(out/"packaged/results/covariates.tsv",sep="\t",index_col="sample_id")
    for table in [origin,got]:
        if set(table.index)!=set(counts.index) or set(table.columns)!=set(counts.columns):
            raise ValueError("Sample or cell-class axes differ")
        if not np.array_equal(table.loc[counts.index,counts.columns].values,counts.values):
            raise ValueError("Cell counts differ after alignment by both labels")
    for table in [inferred.obs,cov]:
        if set(table.index)!=set(meta.index) or list(table.loc[meta.index,"Condition"])!=list(meta["Condition"]):
            raise ValueError("Condition annotation differs")
    with jar.open("rb") as f:
        digest=hashlib.sha256()
        for chunk in iter(lambda: f.read(2**20),b""):
            digest.update(chunk)
        fingerprint=digest.hexdigest()
    report={"jar_sha256":fingerprint,"package":"scCODA","version":"0.1.9","operation":"aggregate",
            "source":"P046 Supplementary Table 7; 7_3 cell metadata, 7_5 replicate-by-class table, 7_2 QC cell totals",
            "input_cells":len(cells),"samples":len(counts),"cell_types":len(counts.columns),
            "compared_count_cells":int(counts.size),"published_zero_entries":int((counts==0).sum().sum()),
            "missing_samples":0,"missing_cell_types":0,
            "all_packaged_and_original_counts_equal_published_after_axis_alignment":True,
            "all_replicate_covariates_identical":True,"total_across_cells":int(counts.values.sum())}
    (out/"aggregate-verification.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_inputs",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("new_private_dir",type=Path)
    a=p.parse_args()
    main(a.private_inputs,a.jar,a.new_private_dir)
