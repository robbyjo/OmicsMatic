"""Replay two Ranis shotgun controls and five named-by-rule Shimao ROH controls, with resumable per-chromosome outputs."""
import argparse, concurrent.futures, json, os
from pathlib import Path
import subprocess, sys

def selected(root):
    shimao=json.loads((root/"targets/P071/participants.json").read_bytes())
    longest=sorted(shimao,key=lambda who:(-shimao[who]["source_sum20"],shimao[who]["table_row"]))[:3]
    zeros=[i for i,r in shimao.items() if r["source_max"]==0]
    assert len(zeros)>=2
    high=max(zeros,key=lambda i:shimao[i]["snps"])
    low=min(zeros,key=lambda i:shimao[i]["snps"])
    pairs=[("P071",i) for i in longest+[high,low]]
    pairs.extend(("P025",i) for i in json.loads((root/"targets/P025/participants.json").read_bytes()))
    assert len(pairs)==len(set(pairs))==7
    return pairs
def invoke(root,paper,who,ch):
    path=root/"calls/standard"/paper/who/f"chr{ch}"
    if (path/"pass.json").is_file():return
    if path.exists():raise RuntimeError((paper,ch,"unfinished diagnostic directory requires review"))
    env=dict(os.environ,MPLBACKEND="Agg",MPLCONFIGDIR=str(root/"mpl"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    with (root/"batch-logs"/(paper+"-"+str(ch)+"-"+str(selected(root).index((paper,who)))+".log")).open("xb") as log:
        subprocess.run([sys.executable,"-B",str(root/"study_replay.py"),str(root),paper,who,str(ch)],
                       check=True,stdout=log,stderr=subprocess.STDOUT,env=env)
def main(root,workers):
    os.nice(15)
    (root/"batch-logs").mkdir(exist_ok=True,mode=0o700)
    samples=selected(root)
    # Start large chromosomes across both papers first; the two qualified chr22 pilots may be resumed.
    jobs=[(p,i,ch) for ch in range(1,23) for p,i in samples]
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        queue={pool.submit(invoke,root,*j):j for j in jobs}
        errors=0
        for future in concurrent.futures.as_completed(queue):
            paper,_,ch=queue[future]
            try:future.result()
            except Exception as e:errors+=1;print("FAILED",paper,ch,type(e).__name__,flush=True)
    assert errors==0,errors
    print("PASS",len(samples),len(jobs),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--workers",type=int,default=8)
    a=p.parse_args();main(a.root,a.workers)
