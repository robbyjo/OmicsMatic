"""Run direct original dupRadar estimates, or compare the normal packaged commands on the identical public BAMs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import subprocess
from study_inputs import RUNS,sha

CASES=[(run,"marked",0) for run in RUNS]+[(RUNS[0],"marked",i) for i in (1,2)]+[(RUNS[0],"original-inputs",0)]
def case_id(case):
    run,mark,strand=case
    return f"{run}-{'unmarked' if mark=='original-inputs' else 'marked'}-s{strand}"
def execute(stage,libs,operation,jar,command,outputs=None):
    stage=stage.resolve()
    scripts=Path(__file__).resolve().parent
    gtf=stage/"original-inputs/chr14.gtf"
    def one(job):
        (version,lib),case=job
        root=(outputs or stage)/operation/version
        root.mkdir(parents=True,exist_ok=True)
        name=case_id(case);run,mark,strand=case
        source=stage/mark/(run+".bam")
        target=root/name
        env=dict(os.environ,R_LIBS_USER=str(lib),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        with (root/(name+".log")).open("wb") as log:
            if operation=="direct":
                args=["Rscript","--vanilla",str(scripts/"study_original.R"),str(source),str(gtf),str(strand),str(target),version]
                subprocess.run(args,check=True,stdout=log,stderr=log,env=env)
            elif operation=="original-package":
                args=["java","-Xmx1g","-jar",str(jar),"dupradar",command,"--bam",str(source),"--gtf",str(gtf),
                      "--stranded",str(strand),"--paired","true","--r-library",str(lib),"--version",version,
                      "--threads","1","--fit",*(["--plot"] if mark=="marked" else []),"--out",str(target)]
                if mark=="original-inputs":
                    if not target.exists():
                        result=subprocess.run(args,stdout=log,stderr=log,env=env)
                        assert result.returncode==2
                    failure=(target/"WARNINGS.md").read_text()
                    assert "nonconverged" in failure and not (target/"rates.tsv").exists()
                    counts_only=root/(name+"-counts")
                    recovered=[v for v in args if v!="--fit"]
                    recovered[-1]=str(counts_only)
                    if not counts_only.exists():subprocess.run(recovered,check=True,stdout=log,stderr=log,env=env)
                    assert (counts_only/"rates.tsv").is_file()
                else:
                    if not target.exists():subprocess.run(args,check=True,stdout=log,stderr=log,env=env)
                    assert all((target/n).is_file() for n in ("rates.tsv","fit.tsv","density.png"))
            else:
                direct=stage/"direct"/version/name
                with (direct/"denominators.tsv").open() as stream:denom=next(csv.DictReader(stream,delimiter="\t"))
                prefix=["java","-Xmx1g","-jar",str(jar),"dupradar"]
                subprocess.run(prefix+["rates","--counts",str(direct/"rates.tsv"),"--mapped-multi",denom["mapped_multi"],
                              "--mapped-unique",denom["mapped_unique"],"--out",str(target)],check=True,stdout=log,stderr=log)
                subprocess.run(prefix+["fit","--rates",str(target/"rates.tsv"),"--out",str(root/(name+"-fit"))],check=True,stdout=log,stderr=log)
        print(operation,version,name,flush=True)
    jobs=[(release,case) for release in libs.items() for case in CASES]
    with ThreadPoolExecutor(4) as pool:list(pool.map(one,jobs))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path);p.add_argument("operation",choices=["direct","original-package","native-package"])
    p.add_argument("--current-lib",type=Path,required=True);p.add_argument("--historical-lib",type=Path,required=True)
    p.add_argument("--outputs",type=Path,help="Separate new directory for a second packaged build");p.add_argument("--jar",type=Path);p.add_argument("--jar-sha");p.add_argument("--original-command",default="analyze-original")
    a=p.parse_args()
    if a.operation!="direct":assert a.jar and a.jar_sha and sha(a.jar)==a.jar_sha
    execute(a.stage,{"1.44.0":a.current_lib,"1.36.0":a.historical_lib},a.operation,a.jar,a.original_command,a.outputs.resolve() if a.outputs else None)
