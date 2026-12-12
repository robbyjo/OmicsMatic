"""Run packaged original HPRep on the 12 depth-matched, complete P046 autosomal inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def run(java, jar, mode, options, log):
    with log.open("x") as out:
        code=subprocess.run([java,"-jar",str(jar),"hprep",mode,*map(str,options),"--no-config","--no-log"],
                            stdout=out,stderr=subprocess.STDOUT).returncode
    if code:
        raise RuntimeError(f"Original {mode} exited {code}; inspect {log.name}.")


def fit(o, name):
    patient=o.study/"full-depth"/name
    raw=patient/"raw"
    output=o.output/"normalization"/name
    arguments=["--script",o.source/"normalize_bins.R","--reg-dir",raw,"--sample",name+".5k","--resolution",5000,
               "--chromosomes",22,"--regression","pospoisson","--rscript",o.rscript,"--out",output]
    run(o.java,o.jar,"original-normalize",arguments,o.output/"logs"/(name+".log"))
    normalized=output/"normalized.txt"
    counts={}
    with normalized.open() as f:
        assert f.readline().split()==["Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"]
        for line in f:
            chrname=line.split(None,1)[0]
            counts[chrname]=counts.get(chrname,0)+1
    with (output/"information-criteria.tsv").open() as f:
        models=list(csv.DictReader(f,delimiter="\t"))
    chroms={"chr"+str(i) for i in range(1,23)}
    assert set(counts)==chroms and len(models)==44
    assert {(r["CHR"],r["SET"]) for r in models}=={(c,s) for c in chroms for s in ["AND","XOR"]}
    return dict(sample=name,source_input_ready_sha256=checksum(patient/"READY.json"),chromosome_rows=counts,
        models=44,normalized_sha256=checksum(normalized),criteria_sha256=checksum(output/"information-criteria.tsv"))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ["jar","source","study","rscript","out"]:
        p.add_argument("--"+key,type=Path,dest="output" if key=="out" else key,required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--workers",type=int,default=2)
    o=p.parse_args()
    assert checksum(o.jar)==o.jar_sha256
    assert checksum(o.source/"HPRep.R")=="135c84b843791294269b48726e12baf9b04cfbf9e9c91924a9e668ebb29a8b3d"
    assert checksum(o.source/"normalize_bins.R")=="46a152ee504054b28f4e83640415e4a8c49d6ce4dc435b9bda7ef5d0185b7c6a"
    samples=sorted(r["sample"] for r in json.loads((o.study/"samples.json").read_text()))
    anchor=o.study/"autosomes-source-anchor-bins.tsv.txt"
    with anchor.open() as f:
        assert f.readline().split()==["chr","start","end"] and sum(1 for _ in f)==31045
    o.output.mkdir(parents=True,exist_ok=False)
    (o.output/"logs").mkdir()
    (o.output/"normalization").mkdir()
    os.link(anchor,o.output/"anchors.tsv")
    pending=set(samples)
    futures={}
    results=[]
    with ThreadPoolExecutor(max_workers=o.workers) as workers:
        while pending or futures:
            for name in sorted(pending.copy()):
                if (o.study/"full-depth"/name/"READY.json").is_file() and len(futures)<o.workers:
                    futures[workers.submit(fit,o,name)]=name
                    pending.remove(name)
                    print("Starting",name,flush=True)
            for future in list(futures):
                if future.done():
                    name=futures.pop(future)
                    results.append(future.result())
                    print("Completed",name,flush=True)
            if pending or futures:
                time.sleep(5)
    (o.output/"normalization.json").write_text(json.dumps(sorted(results,key=lambda r:r["sample"]),indent=2)+"\n")
    with (o.output/"samples.tsv").open("w") as f:
        f.write("sample\tnormalized\tanchors\n")
        for name in samples:
            f.write(f"{name}\tnormalization/{name}/normalized.txt\tanchors.tsv\n")
    arguments=["--samples",o.output/"samples.tsv","--script",o.source/"HPRep.R","--tune-first","IJ356",
               "--tune-second","IJ351","--chromosomes",22,"--resolution",5000,"--range",1000000,
               "--seed",12345,"--rscript",o.rscript,"--out",o.output/"scores"]
    run(o.java,o.jar,"original",arguments,o.output/"logs/scoring.log")
    with (o.output/"scores/scores.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    assert len(samples)==12 and len(rows)==1452
    assert len({(r["sample_a"],r["sample_b"],r["chromosome"]) for r in rows})==1452
    print("Complete",len(rows),"pairwise chromosome scores",flush=True)
