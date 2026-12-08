"""Run the authors' hapROH and packaged adapter on measured Levant genotypes."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess

ROOT=Path("/tmp/omicsmatic-haproh-original-20261208")
PYTHON=ROOT/"runtime/venv/bin/python"
TARGET=ROOT/"targets/Levant_ChL"
REF=Path("/tmp/omicsmatic-haproh-study-20261208/refs/all1240")
CASES={
    "seeded":("I1178",[20],64,19,False),
    "seeded-lowmem":("I1178",[20],64,19,True),
    "unseeded":("I0644",[22],64,None,False),
    "vignette":("I1178",[20],2504,19,True),
    "two-autosomes":("I1178",[20,22],32,21,False),
}


def sha(path):
    with path.open("rb") as file: return hashlib.file_digest(file,"sha256").hexdigest()


def configure(name):
    iid,chroms,nref,seed,low=CASES[name]
    return dict(iid=iid,chs=chroms,path_targets=str(TARGET),h5_path1000g=str((ROOT/"packed" if low else REF)/"chr"),
                meta_path_ref=str(REF/"meta_df_all.csv"),p_model="Eigenstrat",e_model="haploid",n_ref=nref,readcounts=False,
                random_allele=seed is not None,processes=1,logfile=False,save=True,save_fp=False,combine=True)


def direct(name):
    import numpy as np
    from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind,hapsb_ind_lowmem
    args=configure(name)
    seed,low=CASES[name][-2:]
    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)
    (hapsb_ind_lowmem if low else hapsb_ind)(folder_out=str(ROOT/"direct"/name)+"/",**args)


def execute(mode,jar):
    base=ROOT/mode
    base.mkdir(exist_ok=True)
    env=dict(os.environ,MPLBACKEND="Agg",MPLCONFIGDIR=str(ROOT/"runtime/plot-cache"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    for name,(iid,chs,nref,seed,low) in CASES.items():
        dest=base/name
        assert not dest.exists()
        if mode=="direct":
            cmd=[str(PYTHON),"-B",str(ROOT/"original_compare.py"),"one","--case",name]
        else:
            a=configure(name)
            cmd=["java","-jar",str(jar),"haproh","original","--iid",iid,"--chroms",",".join(map(str,chs)),"--n-ref",str(nref),
                 "--target",str(TARGET),"--reference",a["h5_path1000g"],"--meta",a["meta_path_ref"],"--out",str(dest),"--python",str(PYTHON)]
            if low: cmd+=["--lowmem","true"]
            if seed is not None: cmd+=["--seed",str(seed)]
            else: cmd+=["--random-allele","false"]
        with (base/(name+".console")).open("x") as log:
            subprocess.run(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        assert all((dest/iid/f"chr{ch}"/"posterior0.csv").is_file() for ch in chs)
        print(mode,name,"complete",flush=True)


def compare(jar):
    cases={}
    for name,(iid,chs,nref,seed,low) in CASES.items():
        one,two=ROOT/"direct"/name,ROOT/"package"/name
        evidence={}
        for ch in chs:
            rel=Path(iid)/f"chr{ch}"
            products={}
            for f in ("posterior0.csv","map.csv","pos.csv","roh.csv","hap.csv"):
                a,b=one/rel/f,two/rel/f
                assert sha(a)==sha(b)
                products[f]=dict(bytes=a.stat().st_size,sha256=sha(a))
            with (one/rel/"roh.csv").open() as file: blocks=list(csv.DictReader(file))
            sites=len((one/rel/"pos.csv").read_text().splitlines())
            evidence[str(ch)]=dict(sites=sites,blocks=len(blocks),products=products)
        combined=Path(iid+"_roh_full.csv")
        assert sha(one/combined)==sha(two/combined)
        cases[name]=dict(iid=iid,chromosomes=evidence,lowmem=low,seed=seed,n_ref=nref,combined_sha256=sha(one/combined))
    report=dict(status="PASS",source_release="0.70",source_sdist_sha256="731b187de1e1c302d1fb606d9ce8f7cac495d9bfcd6a515fd34f175665622673",
                final_jar_sha256=sha(jar),cases=cases)
    (ROOT/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["one","direct","package","compare"])
    parser.add_argument("--case",choices=CASES)
    parser.add_argument("--jar",type=Path)
    o=parser.parse_args()
    if o.action=="one": direct(o.case)
    elif o.action=="compare": compare(o.jar)
    else: execute(o.action,o.jar)
