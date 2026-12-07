"""Run the paper's source-defined model cases. The R calls and packaged CLI are deliberately separate entry points."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess

def main(work, rscript, oracle, jar, jobs):
    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    cases=[(mode,pop,g) for pop in ("HO","SGDP") for mode in ("adm","graph") for g in
           (("pooled",) if mode=="adm" else ("pooled","Eastern","Western","Central","Sasun"))]
    def one(case):
        mode,pop,which=case
        name="-".join(case);direct=work/"direct"/name;logs=work/"logs";logs.mkdir(exist_ok=True)
        def run(argv,stage):
            with (logs/(name+"-"+stage+".log")).open("w") as log:
                p=subprocess.run(list(map(str,argv)),stdout=log,stderr=subprocess.STDOUT,env=env)
            if p.returncode!=0:raise RuntimeError(name+" "+stage+" failed with exit "+str(p.returncode))
        if not jar:
            run([rscript,"--vanilla",oracle,work,*case],"direct")
        else:
            parent=work/("packaged-"+jar.stem)/name
            parent.mkdir(parents=True,exist_ok=True)
            def cli(stage,op,args):
                dest=parent/stage
                run(["java","-jar",jar,"admixtools2",op,*args,"--rscript",rscript,"--seed","101","--out",dest],stage)
                return dest
            f2=cli("f2","f2-original",["--geno-prefix",work/"inputs"/(mode+"-"+pop)/which/"panel"])
            f2files=list(f2.rglob("f2-blocks.rds"))
            if len(f2files)!=1:raise RuntimeError("Missing f2 output")
            def model(stage,op,args):
                return cli(stage,op,["--f2-rds",f2files[0],*args])
            if mode=="adm":
                args=["--left",direct/"left.txt","--right",direct/"right.txt"]
                model("adm","qpadm-original",["--target","Armenian",*args])
                model("wave","qpwave-original",args)
            else:
                args=["--numstart","10","--return-fstats","true"]
                model("graph","qpgraph-original",["--graph",work/"graphs/figure5.tsv",*args])
                if which=="pooled":
                    model("scaffold","qpgraph-original",["--graph",work/"graphs/scaffold.tsv",*args])
        print(name,flush=True)
    with ThreadPoolExecutor(jobs) as pool:list(pool.map(one,cases))
    if jar:
        for graph in ("figure5","scaffold"):
            dest=work/("packaged-"+jar.stem)/("constraint-"+graph)
            subprocess.run(["java","-jar",str(jar),"admixtools2","graph-constraints","--graph",
                            str(work/"graphs"/(graph+".tsv")),"--out",str(dest)],env=env,check=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);p.add_argument("--rscript",required=True,type=Path);p.add_argument("--oracle",type=Path);p.add_argument("--jar",type=Path);p.add_argument("--jobs",type=int,default=3);a=p.parse_args()
    if bool(a.oracle)==bool(a.jar):p.error("Choose one of --oracle or --jar.")
    main(a.work.resolve(),a.rscript.resolve(),a.oracle.resolve() if a.oracle else None,a.jar.resolve() if a.jar else None,a.jobs)
