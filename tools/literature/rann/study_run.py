"""Run the packaged RANN nearest-neighbor and graph commands on deposited public tissue geometries."""
import argparse
import concurrent.futures
import hashlib
import json
import os
import subprocess
from pathlib import Path

PANELS=["human-all","human-primary","human-first-pass","mouse-healthy"]
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","panels","lib262","out"):cli.add_argument("--"+key,required=True,type=Path)
    cli.add_argument("--workers",type=int,default=2);args=cli.parse_args()
    args.out.mkdir(exist_ok=False)
    jhash=hashlib.sha256(args.jar.read_bytes()).hexdigest()
    def run(case):
        panel,k=case;points=str((args.panels/(panel+".tsv")).resolve())
        root=args.out/f"{panel}-{k}";root.mkdir()
        actions={"native":["nn2","--data",points,"--k",str(k),"--treetype","kd","--searchtype","standard","--eps","0"],
                 "original":["nn2-original","--data",points,"--k",str(k),"--treetype","kd","--searchtype","standard","--eps","0","--r-library",str(args.lib262.resolve()),"--version","2.6.2"],
                 "graph":["graph","--data",points,"--neighbors",str((root/"native/neighbors.tsv").resolve()),"--max-distance","250","--self","drop","--reciprocal","collapse"]}
        for op,opts in actions.items():
            with (root/(op+".log")).open("x") as log:
                cp=subprocess.run(["java","-Xmx6g","-jar",str(args.jar.resolve()),"rann"]+opts+["--out",str((root/op).resolve())],
                                  stdout=log,stderr=subprocess.STDOUT,env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
                if cp.returncode:raise RuntimeError(f"{panel}, k={k} {op} exited {cp.returncode}")
        return dict(panel=panel,k=k,completed=list(actions))
    with concurrent.futures.ThreadPoolExecutor(args.workers) as ex:
        cases=list(ex.map(run,[(p,k) for p in PANELS for k in (6,7)]))
    (args.out/"executed.json").write_text(json.dumps(dict(jar_sha256=jhash,cases=cases),indent=2)+"\n")
if __name__=="__main__":main()
