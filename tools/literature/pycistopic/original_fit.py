"""Compare packaged fits against genuine pycisTopic 2.0a0 Gibbs/MALLET candidate models."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from original_binarization import jar_sha


def env():
    out=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",MPLBACKEND="Agg",
             PYTHONNOUSERSITE="1",RAY_USAGE_STATS_ENABLED="0",RAY_ADDRESS="local",
             RAY_num_server_call_thread="2",RAY_gcs_server_rpc_server_thread_num="2",
             RAY_gcs_server_rpc_client_thread_num="2",RAY_object_manager_rpc_threads_num="2")
    return out


def prepare(path):
    import numpy as np
    from scipy import io,sparse
    path.mkdir(parents=True,exist_ok=False)
    rng=np.random.RandomState(412);nr=50;nc=36
    a=(rng.rand(nr,nc)<(.12+.55*((np.arange(nr)[:,None]%3)==(np.arange(nc)[None,:]%3)))).astype("int32")
    a *= rng.randint(1,5,size=a.shape).astype("int32");a[0,:]=4;a[:,0]=3
    a[9,:]=0;a[-1,:]=0
    regions=[f"chr1:{i*100}-{i*100+50}" for i in range(nr)]
    cells=[f"cell{i:02d}-donor1" for i in range(nc)]
    (path/"regions.tsv").write_text("\n".join(regions)+"\n");(path/"cells.tsv").write_text("\n".join(cells)+"\n")
    (path/"regions.bed").write_text("".join(f"chr1\t{i*100}\t{i*100+50}\tpeak-{i:02d}\n" for i in range(nr)))
    with gzip.open(path/"counts.mtx.gz","wb") as f:io.mmwrite(f,sparse.csr_matrix(a),field="integer",symmetry="general")


def original(inputs,out,backend,mallet):
    import pandas as pd
    from scipy import io
    from pycisTopic.cistopic_class import create_cistopic_object
    from pycisTopic.lda_models import run_cgs_models,run_cgs_models_mallet
    os.environ.update(env())
    out.mkdir(parents=True,exist_ok=False)
    regions=(inputs/"regions.tsv").read_text().splitlines();cells=(inputs/"cells.tsv").read_text().splitlines()
    with gzip.open(inputs/"counts.mtx.gz","rb") as stream: matrix=io.mmread(stream).tocsr().astype("int32")
    obj=create_cistopic_object(matrix,cell_names=cells,region_names=regions,tag_cells=False,is_acc=2)
    assert obj.region_names==[r for i,r in enumerate(regions) if i not in (9,49)] and obj.cell_names==cells
    (out/"removed.tsv").write_text("\n".join(r for r in regions if r not in obj.region_names)+"\n")
    params=dict(n_topics=[2,3],n_cpu=1,n_iter=35,random_state=555,alpha=50.0,alpha_by_topic=True,eta=0.1,eta_by_topic=False)
    with tempfile.TemporaryDirectory(prefix="pct-orig-") as tmp:
        if backend=="mallet":
            models=run_cgs_models_mallet(obj,**params,mallet_path=str(mallet),tmp_path=tmp+"/")
        else:
            models=run_cgs_models(obj,**params,include_dashboard=False,_temp_dir=tmp,
                                  object_store_memory=100*1024**2,_memory=380*1024**2)
    scores=[]
    for mdl in models:
        k=mdl.n_topic
        mdl.topic_region.to_csv(out/f"region-{k}.tsv",sep="\t",index_label="region",float_format="%.17g")
        mdl.cell_topic.T.to_csv(out/f"cell-{k}.tsv",sep="\t",index_label="cell",float_format="%.17g")
        scores.append(dict(topics=k,**{name:float(value) for name,value in mdl.metrics.loc["Metric"].items()}))
    pd.DataFrame(scores).to_csv(out/"metrics.tsv",sep="\t",index=False,float_format="%.17g")


def compare(inputs,originals,jar,mallet,out):
    import numpy as np
    import pandas as pd
    out.mkdir(parents=True,exist_ok=False)
    results={}
    for backend in ("mallet","lda"):
        target=out/backend;ref=originals/backend
        cmd=[os.environ.get("OMICSMATIC_JAVA","java"),"-jar",str(jar),"pycistopic","fit","--matrix",str(inputs/"counts.mtx.gz"),
             "--regions",str(inputs/"regions.bed"),"--cells",str(inputs/"cells.tsv"),"--topics","2,3","--select","3",
             "--backend",backend,"--python",sys.executable,"--is-acc","2","--iterations","35","--workers","1",
             "--seed","555","--alpha","50","--eta","0.1","--out",str(target)]
        if backend=="mallet":cmd += ["--mallet",str(mallet)]
        with (out/(backend+".log")).open("w") as log:
            subprocess.run(cmd,env=env(),stdout=log,stderr=subprocess.STDOUT,check=True)
        expected_removed=(ref/"removed.tsv").read_text().splitlines()
        removed=pd.read_csv(target/"results/removed-regions.tsv",sep="\t")["region"].to_list()
        assert removed==expected_removed and len(removed)==2
        with (target/"results/region-lineage.tsv").open(newline="") as f:
            lineage=list(csv.DictReader(f,delimiter="\t"))
        names=(inputs/"regions.tsv").read_text().splitlines()
        assert len(lineage)==len(names)
        for i,(row,name) in enumerate(zip(lineage,names),1):
            assert int(row["input_row"])==i and row["region"]==name and row["bed_name"]==f"peak-{i-1:02d}"
            expected=name not in removed
            assert row["retained"].lower() in ({"true","1"} if expected else {"false","0"})
        assert "region" in (target/"WARNINGS.md").read_text().lower()
        values={}
        def compare_table(label,l,r):
            a=pd.read_csv(l,sep="\t",index_col=0,float_precision="round_trip")
            b=pd.read_csv(r,sep="\t",index_col=0,float_precision="round_trip")
            assert list(a.index)==list(b.index) and set(a.columns)==set(b.columns),(label,a.columns,b.columns)
            b=b[a.columns];x=a.to_numpy(dtype=float);y=b.to_numpy(dtype=float)
            np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-12,equal_nan=True,err_msg=label)
            values[label]={"rows":len(a),"columns":len(a.columns),"values":int(x.size),"max_abs_error":float(np.nanmax(abs(x-y)))}
        for k in (2,3):
            for axis,file in [("region","topic-region"),("cell","cell-topic")]:
                compare_table(f"{axis}-{k}",ref/f"{axis}-{k}.tsv",target/f"results/models/{k}/{file}.tsv")
        compare_table("metrics",ref/"metrics.tsv",target/"results/metrics.tsv")
        results[backend]={"input_regions":50,"retained_regions":48,"cells":36,"dropped_regions":removed,
                          "seed":555,"iterations":35,"workers":1,"accessibility_threshold":2,
                          "selected_topic_count":3,"source_lineage_rows":len(lineage),"comparisons":values}
    (out/"ORIGINAL-FITTING.json").write_text(json.dumps({"jar_sha256":jar_sha(jar),"backends":results},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["inputs","original","compare"])
    p.add_argument("--inputs",type=Path,required=True);p.add_argument("--out",type=Path);p.add_argument("--originals",type=Path)
    p.add_argument("--mallet",type=Path);p.add_argument("--backend",choices=["mallet","lda"]);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if a.action=="inputs":prepare(a.inputs)
    elif a.action=="original":original(a.inputs,a.out,a.backend,a.mallet)
    else:compare(a.inputs,a.originals,a.jar,a.mallet,a.out)
