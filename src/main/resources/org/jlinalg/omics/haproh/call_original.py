"""Run the installed, source-verified hapROH autosomal caller. Invoked by HaprohOriginal."""
import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import random
import sys


def boolean(value):
    if value not in ("true","false"): raise ValueError("Boolean options take true or false")
    return value == "true"


def strings(value):
    return [] if value=="" else value.split(",")


def probe():
    import numpy, scipy, pandas, h5py, pysam, matplotlib, psutil, numdifftools
    from hapsburg import cfunc
    from hapsburg.PackagesSupport import hapsburg_run as run
    if version("hapROH")!="0.70": raise ValueError("hapROH 0.70 required; found " + version("hapROH"))
    expected=json.loads(Path(__file__).with_name("source-files.json").read_text())
    package=Path(run.__file__).resolve().parents[1]
    for name,digest in expected.items():
        if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest:
            raise ValueError("Installed hapROH source differs from the 0.70 release: " + name)
    print("Python",sys.version.split()[0],*[n+"="+version(n) for n in ("hapROH","numpy","scipy","pandas","h5py","pysam","matplotlib","psutil","numdifftools")])
    return run


def main():
    run=probe()
    if sys.argv[1:]==["--probe"]: return
    from numpy import random as nr
    import h5py
    p=argparse.ArgumentParser()
    for k in ("iid","chroms","target","target-format","reference","meta","out","emission","post-model",
              "exclude-pops","contam-pops"):
        p.add_argument("--"+k)
    for k in ("lowmem","readcounts","diploid-ref","random-allele","save-full"):
        p.add_argument("--"+k,type=boolean)
    for k in ("n-ref","threads","seed"):
        p.add_argument("--"+k,type=int)
    for k in ("error-rate","ref-error-rate","roh-in","roh-out","roh-jump","cutoff-post","max-gap","initial-min",
              "final-min","min-len1","min-len2","downsample","contamination"):
        p.add_argument("--"+k,type=float)
    o=p.parse_args()
    chs=list(map(int,o.chroms.split(",")))
    # Low-memory code requires a packed dataset in every selected reference chromosome.
    for ch in chs:
        file=o.reference if o.reference.endswith(".hdf5") else o.reference+str(ch)+".hdf5"
        dataset="calldata/GTbinary" if o.lowmem else "calldata/GT"
        with h5py.File(file,"r") as h:
            if dataset not in h:
                raise ValueError(f"{file} lacks {dataset}. Supply the matching reference format, or use dense mode with --lowmem false.")
    if o.seed is not None:
        random.seed(o.seed)
        nr.seed(o.seed)
    params=dict(iid=o.iid,chs=chs,h5_path1000g=o.reference,meta_path_ref=o.meta,folder_out=o.out+"/",
                e_model=o.emission,p_model="Eigenstrat" if o.target_format=="eigenstrat" else "HDF5", post_model=o.post_model,
                n_ref=o.n_ref,processes=o.threads,readcounts=o.readcounts,diploid_ref=o.diploid_ref,random_allele=o.random_allele,
                exclude_pops=strings(o.exclude_pops),conPop=strings(o.contam_pops),downsample=o.downsample or False,c=o.contamination,
                e_rate=o.error_rate,e_rate_ref=o.ref_error_rate,roh_in=o.roh_in,roh_out=o.roh_out,roh_jump=o.roh_jump,
                cutoff_post=o.cutoff_post,max_gap=o.max_gap,roh_min_l_initial=o.initial_min,roh_min_l_final=o.final_min,
                min_len1=o.min_len1,min_len2=o.min_len2,save=True,save_fp=o.save_full,logfile=False,combine=True)
    params["path_targets_prefix" if o.target_format=="hdf5-by-chromosome" else "path_targets"]=o.target
    (run.hapsb_ind_lowmem if o.lowmem else run.hapsb_ind)(**params)


if __name__=="__main__":
    main()
