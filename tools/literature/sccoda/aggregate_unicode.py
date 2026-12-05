"""Check the ordered native aggregation against release from_scanpy for ordinary Unicode observation labels."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import anndata as ad
import numpy as np
import pandas as pd
from sccoda.util.cell_composition_data import from_scanpy


def verify(jar, scratch):
    scratch.mkdir(parents=True,exist_ok=False)
    labels=["\U0001f600","\ue000","a","\u03b2"]
    observations=pd.DataFrame({
        "sample_id":[labels[0],labels[1],labels[2],labels[3],labels[0],None],
        "cell_type":[labels[3],labels[2],labels[0],labels[1],labels[0],labels[3]]},index=list("ABCDEF"))
    annotations=pd.DataFrame({"study_group":["first","second","first","second"]},index=labels)
    original=from_scanpy(ad.AnnData(X=np.ones((len(observations),1),dtype=np.float32),obs=observations),
                         "cell_type","sample_id",covariate_df=annotations)
    table=observations.join(annotations,on="sample_id")
    table.to_csv(scratch/"cells.tsv",sep="\t",na_rep="",index=False)
    with (scratch/"run.log").open("w") as log:
        subprocess.run(["java","-jar",str(jar),"sccoda","aggregate","--cells",str(scratch/"cells.tsv"),"--covariate","study_group",
                        "--out",str(scratch/"packaged")],stdout=log,stderr=log,check=True)
    out=scratch/"packaged/results"
    with (out/"counts.tsv").open(encoding="utf-8") as t:
        header,*rows=csv.reader(t,delimiter="\t")
    assert header[1:]==list(original.var_names)==sorted(labels)
    assert [r[0] for r in rows]==list(original.obs_names)==sorted(labels)
    assert np.array_equal([[int(x) for x in r[1:]] for r in rows],original.X)
    native=pd.read_csv(out/"covariates.tsv",sep="\t",index_col=0,dtype=str)
    assert list(native.index)==list(original.obs_names) and list(native["study_group"])==list(original.obs["study_group"])
    assert int(np.sum(original.X))==5 and "WARNING" in (scratch/"packaged/WARNINGS.md").read_text()
    h=hashlib.sha256()
    with jar.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024),b""): h.update(block)
    return dict(status="passed",jar_sha256=h.hexdigest(),scCODA_version="0.1.9",pandas_version=pd.__version__,input_rows=6,
                retained_rows=5,sample_rows=4,cell_type_columns=4,all_count_cells_equal=True,ordered_type_and_sample_labels_equal=True,
                aligned_covariate_values_equal=True,missing_label_warning=True,
                sorting="Unicode code points for ordinary string labels, including U+E000 and U+1F600")


if __name__=="__main__":
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument("--jar",type=Path,required=True)
    c.add_argument("--out",type=Path,required=True)
    a=c.parse_args()
    d=verify(a.jar,a.out)
    (a.out/"aggregate-unicode.json").write_text(json.dumps(d,indent=2)+"\n",encoding="utf-8")
