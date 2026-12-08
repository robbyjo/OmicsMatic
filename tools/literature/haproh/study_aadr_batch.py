"""Run public AADR v66.p1 figure-matched controls, excluding unpooled Ranis12 fragments."""
import argparse, concurrent.futures, json, os
from pathlib import Path
import subprocess, sys

def main(root,workers):
    people=json.loads((root/"targets/P025-AADR/participants.json").read_bytes())
    selected=[who for who,r in people.items() if "constituent" not in r["label"]]
    assert len(selected)==11
    os.nice(15)
    logs=root/"aadr-batch-logs";logs.mkdir(exist_ok=True)
    env=dict(os.environ,MPLBACKEND="Agg",MPLCONFIGDIR=str(root/"mpl"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    def work(who,ch):
        case=root/"calls/standard/P025-AADR"/who/f"chr{ch}"
        if (case/"pass.json").is_file():return
        if case.exists():raise RuntimeError(f"Unfinished chromosome {ch}, review its log")
        with (logs/f"sample{selected.index(who)}-chr{ch}.log").open("xb") as log:
            subprocess.run([sys.executable,"-B",str(root/"study_replay.py"),str(root),"P025-AADR",who,str(ch)],env=env,check=True,stdout=log,stderr=subprocess.STDOUT)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(work,who,ch) for ch in range(1,23) for who in selected]
        for f in concurrent.futures.as_completed(jobs):f.result()
    print("PASS",len(selected),len(jobs))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--workers",type=int,default=10)
    a=p.parse_args();main(a.root,a.workers)
