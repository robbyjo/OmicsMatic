"""Compare original v2 full human R models with the packaged RDS and tabular entry points."""
import argparse,concurrent.futures,csv,json,math,os,subprocess
from pathlib import Path
from original_install import PREFIX,digest,save
CASES=[("monocytes","aupr_corrected",15,250),("monocytes","pearson",10,100),
       ("t-cells","auroc",15,150),("t-cells","aupr",0,30)]
def command(jar,o):return ["java","-jar",jar,"nichenet","original",*[v for k,x in o.items() for v in ("--"+k,str(x))]]
def compare_table(x,y,num):
    with x.open() as a,y.open() as b:
        source=list(csv.DictReader(a,delimiter="\t"));result=list(csv.DictReader(b,delimiter="\t"))
    assert len(source)==len(result),(x,y)
    numeric=undefined=0;maximum=0
    for first,second in zip(source,result):
        assert first.keys()==second.keys()
        for k,v in first.items():
            other=second[k]
            if k not in num:assert v==other,(k,v,other);continue
            if v in ("NA","NaN"):
                assert other in ("NA","NaN");undefined+=1;continue
            delta=abs(float(v)-float(other));assert math.isfinite(delta) and delta<=2e-12,(k,v,other)
            numeric+=1;maximum=max(maximum,delta)
    return dict(rows=len(source),numeric=numeric,undefined=undefined,maximum_absolute_error=maximum)

def main(r,jar):
    tag=digest(jar);stage=r/("packaged-"+tag[:12]);stage.mkdir(exist_ok=True)
    base=r/"input";ref=r/"refs";lib=PREFIX/"R-library"
    def run(c):
        name,rank,k,n,mode=c;p=base/name;title=name+"-"+rank
        d=stage/(title+"-"+mode);direct=r/"direct"/title
        args=dict(model=ref/"ligand_target_matrix_nsga2r_final.rds" if mode=="rds" else base/"model.tsv.gz",geneset=p/"geneset.txt",
            background=p/"background.txt",ligands=p/"ligands.txt",receptors=p/"receptors.txt",**{"r-library":lib,"rank-by":rank,
            "top-targets":n,"lr-network":ref/"lr_network_human_21122021.rds" if mode=="rds" else base/"lr.tsv",
            "weighted-lr":ref/"weighted_networks_nsga2r_final.rds" if mode=="rds" else base/"weighted-lr.tsv"},out=d)
        if k:args["top-ligands"]=k
        if not d.exists():
            with (stage/(d.name+".log")).open("w") as log:subprocess.run(command(jar,args),stdout=log,stderr=subprocess.STDOUT,check=True)
        assert json.loads((d/"analysis-status.json").read_text())["exit_code"]==0
        tables={}
        for file,numeric in [("activities.tsv",{"auroc","aupr","aupr_corrected","pearson","rank"}),("target-links.tsv",{"weight"}),("receptor-links.tsv",{"weight"})]:
            tables[file]=compare_table(direct/file,d/file,numeric)
        compare='a<-commandArgs(TRUE);x<-readRDS(a[1]);y<-readRDS(a[2]);stopifnot(identical(x$activities,y$activities),identical(x$targets,y$targets),identical(x$selected_ligands,y$selected_ligands));cat(identical(x,y))'
        q=subprocess.check_output(["Rscript","--vanilla","-e",compare,direct/"expected.rds",d/"original.rds"],text=True).strip()
        if mode=="rds":assert q=="TRUE"
        return dict(profile=title,input_format=mode,rank=rank,top_ligands=k or "all",top_targets=n,tables=tables,
            raw_R_activities_targets_and_selection_identical=True,whole_return_object_identical=q=="TRUE")
    with concurrent.futures.ThreadPoolExecutor(2) as pool:results=list(pool.map(run,[(*x,mode) for x in CASES for mode in ["rds","tsv"]]))
    dims=list(map(int,(base/"model-dimensions.tsv").read_text().split()))
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=tag,source_version="2.2.0",cohort="public processed 10x PBMC3k from one healthy donor",
        observational=True,measured_cells=2638,measured_genes=11505,prior_targets=dims[0],prior_ligands=dims[1],union_of_measured_candidate_ligands=dims[2],
        profiles=results,total_numeric_checks=sum(v["numeric"] for p in results for v in p["tables"].values()),
        total_activity_rows=sum(p["tables"]["activities.tsv"]["rows"] for p in results),
        maximum_absolute_error=max(v["maximum_absolute_error"] for p in results for v in p["tables"].values())))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);a=p.parse_args();main(a.root.resolve(),a.jar.resolve())
