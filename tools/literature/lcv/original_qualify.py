"""Compare six genome-wide direct R fits against the packaged original caller."""
import argparse, concurrent.futures, csv, json, math, os, subprocess
from pathlib import Path
from original_runtime import PREFIX,sha,save

PROFILES=[
    ("height-bmi","height-bmi","default",[]),("swapped","bmi-height","default",[]),
    ("negated","height-negated-bmi","default",[]),
    ("weighted","weighted","weighted",["--blocks","41","--sig-threshold","30"]),
    ("fixed","height-bmi","fixed",["--blocks","27","--trait-intercept","fixed","--cross-intercept","fixed","--n1","1","--n2","1","--overlap-intercept","-0.05"]),
    ("fixed-cross","height-bmi","cross",["--blocks","31","--cross-intercept","fixed","--overlap-intercept","0"]),
]
FIELD_MAP={"zscore":"zscore","pval.gcpzero.2tailed":"p_gcp_zero","gcp.pm":"gcp","gcp.pse":"gcp_se","rho.est":"rho","rho.err":"rho_se",
    "pval.fullycausal1":"p_gcp_plus1","pval.fullycausal2":"p_gcp_minus1","h2.zscore1":"h2_z1","h2.zscore2":"h2_z2"}

def main(root,jar):
    digest=sha(jar);tag=digest[:12]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    def call(profile):
        name,tab,mode,opts=profile
        input=root/"input"/(tab+".tsv");direct=root/"direct"/name
        out=root/("packaged-"+tag)/name
        if not (direct/"expected.tsv").is_file():
            direct.mkdir(parents=True,exist_ok=True)
            with (direct/"log").open("w") as log:subprocess.run(["Rscript","--vanilla",root/"original_direct.R",PREFIX,input,direct,mode],stdout=log,stderr=subprocess.STDOUT,check=True,env=env)
        out.parent.mkdir(exist_ok=True)
        if not out.exists():
            command=["java","-jar",jar,"lcv","original","--input",input,"--source",PREFIX,"--out",out,*opts]
            with (out.parent/(name+".log")).open("w") as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,env=env)
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==0
        with (out/"result.tsv").open() as stream:result=next(csv.DictReader(stream,delimiter="\t"))
        with (direct/"expected.tsv").open() as stream:expected={FIELD_MAP[n]:float(v) for n,v in csv.reader(stream,delimiter="\t")}
        assert set(expected)==set(result)==set(FIELD_MAP.values())
        differences=[abs(expected[k]-float(result[k])) for k in result]
        assert all(math.isfinite(d) for d in differences) and max(differences)<1e-12
        p=subprocess.run(["Rscript","--vanilla","-e",'a<-commandArgs(TRUE);stopifnot(identical(readRDS(a[1]),readRDS(a[2])))',
            direct/"original.rds",out/"original.rds"],check=True,env=env)
        return dict(name=name,genomewide=True,fields_compared=len(result),max_abs_error=max(differences),original_r_object_identical=p.returncode==0,
            options=opts,input_rows=int((out/"runtime.tsv").read_text().splitlines()[1].split("\t")[1]))
    with concurrent.futures.ThreadPoolExecutor(2) as pool:reports=list(pool.map(call,PROFILES))
    def vals(p):
        with (root/("packaged-"+tag)/p/"result.tsv").open() as f:return {k:float(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
    b,s,n=[vals(k) for k in ["height-bmi","swapped","negated"]]
    swap_fields={"h2_z1":"h2_z2","h2_z2":"h2_z1","p_gcp_plus1":"p_gcp_minus1","p_gcp_minus1":"p_gcp_plus1"}
    diff_swap=max(abs(s[swap_fields.get(k,k)]-v*(-1 if k in ["gcp","zscore"] else 1)) for k,v in b.items())
    diff_neg=max(abs(n[k]-v*(-1 if k=="rho" else 1)) for k,v in b.items())
    assert max(diff_swap,diff_neg)<1e-10
    save(root/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=digest,reference_source="Neale Lab UK Biobank round 2",
        population="European ancestry, both sexes",traits=["standing height (50_irnt)","body mass index (21001_irnt)"],
        genotyped_trait_inputs="public signed genome-wide summary statistics",contigs=22,input_qc=json.loads((root/"inputs.json").read_text()),
        profiles=reports,formal_scope="Computational source parity on these independent anthropometric traits.",
        total_scalar_comparisons=sum(p["fields_compared"] for p in reports),
        maximum_absolute_error=max(p["max_abs_error"] for p in reports),
        trait_order_reversal_error=diff_swap,trait2_signed_effect_reversal_error=diff_neg))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);a=p.parse_args();main(a.root.resolve(),a.jar.resolve())
