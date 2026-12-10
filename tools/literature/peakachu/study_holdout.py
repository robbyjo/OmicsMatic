"""Train a chromosome-held-out P003 PLAC benchmark on measured contacts and published peak-anchored pairs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import cooler
import h5py
import pandas as pd


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def training_windows(log):
    windows = {chrom: {"positive": int(pos), "negative": int(neg)}
               for chrom, pos, neg in re.findall(r"^(chr\d+) pos/neg:\s+(\d+)\s+(\d+)$", log.read_text(), re.M)}
    if set(windows) != {"chr20", "chr21", "chr22"}:
        raise ValueError("Missing leave-one-chromosome-out training counts in Peakachu log")
    return windows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["maps","training-maps","labels","out","python","peakachu"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--seed",type=int,default=30021)
    args=p.parse_args()
    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    bins,pixels,offset,record=[],[],0,{}
    for ch in ["chr20","chr21","chr22"]:
        folder=args.maps/"HFF-PLAC" if ch=="chr21" else args.training_maps/ch
        meta=json.loads((folder/"map.json").read_text())
        assert meta["chromosome"]==ch and not meta["source_has_weight"] and meta["accession"]=="4DNFI9REIU8H"
        matrix=folder/"chr.cool"
        assert sha(matrix)==meta["projection_sha256"]
        c=cooler.Cooler(str(matrix))
        frame=c.bins()[:][["chrom","start","end"]].copy()
        frame["chrom"]=frame["chrom"].astype(str)
        contact=c.pixels()[:]
        contact["bin1_id"]+=offset
        contact["bin2_id"]+=offset
        bins.append(frame)
        pixels.append(contact)
        offset+=len(frame)
        record[ch]={"bins":len(frame),"cis_pixels":len(contact),"counts":int(contact["count"].sum()),
                    "original_chromosome_map_sha256":sha(matrix)}
    matrix=out/"three-chromosomes.cool"
    cooler.create_cooler(str(matrix),pd.concat(bins,ignore_index=True),pd.concat(pixels,ignore_index=True),
                         ordered=True,assembly="GRCh38")
    with h5py.File(matrix,"r+") as f:
        f.attrs["creation-date"]="1970-01-01T00:00:00"
    selected=[]
    for row in args.labels.read_bytes().splitlines(keepends=True):
        fields=row.split()
        if fields[0]==fields[3] and fields[0] in (b"chr20",b"chr22"):
            selected.append(row)
    positive=out/"training.bedpe"
    positive.write_bytes(b"".join(selected))
    assert len(selected)==662 and not any(b"chr21" in s.split() for s in selected)
    for chrom in record:
        record[chrom]["training_rows"]=sum(s.startswith(chrom.encode()+b"\t") for s in selected)
    launcher=("import sys,random,os,runpy,numpy as np;"
              "seed=int(sys.argv.pop(1));random.seed(seed);np.random.seed(seed);"
              "sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')")
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONHASHSEED="0")
    def cmd(argv,log):
        with (out/log).open("w") as f:
            subprocess.run(list(map(str,argv)),check=True,env=env,stdout=f,stderr=subprocess.STDOUT)
    cmd([args.python,"-c",launcher,args.seed,args.peakachu,"train","-p",matrix,"-b",positive,"-r","5000",
         "-w","6","--nproc","1","--clr-weight-name","raw","-O",out/"models"],"train.log")
    mdl=out/"models/chr21.pkl"
    score=out/"scores.bedpe"
    cmd([args.peakachu,"score_chromosome","-p",args.maps/"HFF-PLAC/chr.cool","-C","chr21","-m",mdl,
         "-r","5000","-l","6","-u","300","--minimum-prob","0.5","--clr-weight-name","raw","-O",score],"score.log")
    pools={}
    for t in ["0.80","0.90","0.95"]:
        f=out/("loops-"+t+".bedpe")
        cmd([args.peakachu,"pool","-i",score,"-r","5000","-t",t,"-o",f],"pool-"+t+".log")
        pools[t]={"records":sum(1 for _ in f.open()),"sha256":sha(f)}
    result={"training_assay":"4DNFI9REIU8H","resolution":5000,"chromosomes":record,"eligible_source":"author peak-anchored component",
            "training_windows_by_holdout":training_windows(out/"train.log"),
            "seed":args.seed,"nproc":1,"width":6,"reference_labels_sha256":sha(args.labels),
            "training_labels_sha256":sha(positive),"three_chromosome_map_sha256":sha(matrix),
            "heldout":"chr21","trained_model_sha256":sha(mdl),"predicted_pixels":sum(1 for _ in score.open()),
            "scores_sha256":sha(score),"pool":pools}
    (out/"holdout.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
