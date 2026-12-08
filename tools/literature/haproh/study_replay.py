"""Run an upstream hapROH chromosome on its original reference and emit compact reproducibility metrics."""
import argparse
import contextlib
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from hapsburg.PackagesSupport.hapsburg_run import hapsb_chrom, hapsb_chrom_lowmem

def run(root,paper,individual,chromosome,lowmem=False):
    source=root/"targets"/paper
    population=json.loads((source/"participants.json").read_bytes())
    assert individual in population and 1<=chromosome<=22
    mode="lowmem" if lowmem else "standard"
    name=f"{paper}-{individual}-{chromosome}"
    dest=root/"calls"/mode/paper/individual/f"chr{chromosome}"
    dest.mkdir(parents=True,exist_ok=False,mode=0o700)
    seed=int.from_bytes(hashlib.sha256(name.encode()).digest()[:4],"big")
    np.random.seed(seed)
    reference=(root/"packed" if lowmem else root/"refs/all1240")/"chr"
    start=time.monotonic()
    func=hapsb_chrom_lowmem if lowmem else hapsb_chrom
    # Individual-wrapper defaults from hapROH 0.70. Its chromosome function alone defaults to a 5-cM final minimum.
    with (dest/"run.log").open("x") as log, contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
        result=func(iid=individual,ch=chromosome,save=True,save_fp=False,n_ref=2504,diploid_ref=True,
                  exclude_pops=[],e_model="haploid",p_model="Eigenstrat",readcounts=False,random_allele=True,
                  path_targets=str(source/f"chr{chromosome}"),h5_path1000g=str(reference),
                  meta_path_ref=str(root/"refs/all1240/meta_df_all.csv"),folder_out=str(dest)+"/",
                  logfile=False,roh_min_l_final=0.04)
    results=list(dest.rglob("roh.csv"))
    assert len(results)==1, list(p.name for p in dest.rglob("*.csv"))
    receipt=dict(status="PASS",paper=paper,chromosome=chromosome,seed=seed,runtime_seconds=time.monotonic()-start,
                 segment_path=str(results[0].relative_to(dest)),sha256=hashlib.sha256(results[0].read_bytes()).hexdigest())
    with (dest/"pass.json").open("x") as out:json.dump(receipt,out,indent=2);out.write("\n")
    return receipt
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("paper",choices=["P071","P025","P025-AADR"])
    p.add_argument("individual");p.add_argument("chromosome",type=int);p.add_argument("--lowmem",action="store_true")
    a=p.parse_args();run(a.root,a.paper,a.individual,a.chromosome,a.lowmem)
