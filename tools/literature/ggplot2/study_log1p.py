"""Check the ggplot2 log1p domain separately from P129's nonnegative observed counts."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","rscript342","lib342","rscript403","out"):
        p.add_argument(key,type=Path)
    args = p.parse_args()
    args.out.mkdir()
    finite = [-0.5,0.0,0.5,1.0]
    with_domain = [-2.0,-1.0,*finite]
    inputs = {}
    for name,values in (("finite",finite),("out_of_domain",with_domain)):
        path = args.out/(name+".tsv")
        path.write_text("x\ty\n"+"".join(f"{x}\t{x}\n" for x in values))
        inputs[name] = path
    code = ('suppressPackageStartupMessages(library(ggplot2)); '
            'd=read.delim(commandArgs(TRUE)[1]); '
            'p=ggplot(d,aes(x,y))+geom_point()+scale_x_continuous(trans="log1p")+scale_y_continuous(trans="log1p"); '
            'b=suppressWarnings(ggplot_build(p))$data[[1]]; '
            'write.table(b[c("x","y")],commandArgs(TRUE)[2],sep="\\t",row.names=FALSE,quote=FALSE,na="NA")')
    def read(path):
        with path.open() as f:
            return list(csv.DictReader(f,delimiter="\t"))
    result = {"scope":"Artificial transform-domain checks, separate from the 1,015 nonnegative P129 study pairs",
              "jar_sha256":hashlib.sha256(args.jar.read_bytes()).hexdigest(),"runs":{}}
    for version,rs in (("3.4.2",args.rscript342),("4.0.3",args.rscript403)):
        reference=args.out/("reference-"+version+".tsv")
        env=dict(os.environ,LC_ALL="C")
        if version=="3.4.2":
            env["R_LIBS_USER"]=str(args.lib342)
        subprocess.run([str(rs),"--vanilla","-e",code,str(inputs["out_of_domain"]),str(reference)],check=True,env=env)
        ref=read(reference)
        if len(ref)!=6 or any(ref[i][c]!=v for c in ("x","y") for i,v in enumerate(("NA","-Inf"))):
            raise ValueError("Original R domain changed")
        runs={}
        for mode,source in inputs.items():
            for engine in ("render","render-original"):
                name=version+"-"+mode+"-"+engine
                out=args.out/name
                cmd=["java","-jar",str(args.jar),"ggplot2",engine,"--input",str(source),"--geom","point",
                     "--x","x","--y","y","--x-transform","log1p","--y-transform","log1p","--out",str(out)]
                if engine=="render":
                    cmd+=["--stat-version",version]
                else:
                    cmd+=["--rscript",str(rs),"--require-version",version]
                    if version=="3.4.2":
                        cmd+=["--library",str(args.lib342)]
                proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding="utf-8",env=env)
                if engine=="render" and mode=="out_of_domain":
                    diagnostic=(out/"WARNINGS.md").read_text()
                    if proc.returncode!=2 or "domain" not in diagnostic.lower():
                        raise ValueError(name+" expected FAIL2 with an explicit transform domain diagnostic")
                    runs[name]={"exit":2,"diagnostic":diagnostic.strip()}
                    continue
                if proc.returncode!=0:
                    raise ValueError(name+": "+proc.stdout)
                observed=read(out/"layer.tsv")
                expected=ref if mode=="out_of_domain" else ref[2:]
                if len(observed)!=len(expected):
                    raise ValueError("Changed row count: "+name)
                maximum=0.
                for a,b in zip(observed,expected):
                    for field in ("x","y"):
                        if b[field] in ("NA","-Inf"):
                            if a[field]!=b[field]:
                                raise ValueError(name+": changed nonfinite coordinate")
                        else:
                            delta=abs(float(a[field])-float(b[field]))
                            if not math.isfinite(delta) or delta>1e-12:
                                raise ValueError(name+": changed finite coordinate")
                            maximum=max(maximum,delta)
                runs[name]={"exit":0,"coordinates_per_axis":[r["x"] for r in observed],"max_abs_finite":maximum}
        result["runs"][version]=runs
    (args.out/"STUDY-LOG1P-DOMAIN.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
