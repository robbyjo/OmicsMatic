"""Qualify P242's compiled FAME and the packaged native fitter against independent dense R equations."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess


CASES = {
    "one": ("one.txt", 0, 7, False, False),
    "inside": ("partition.txt", 1, 8, False, False),
    "outside": ("partition.txt", 1, 7, False, False),
    "adjusted": ("partition.txt", 1, 8, True, False),
    "adjusted-fixed": ("partition.txt", 1, 8, True, True),
}
SEED = 946684800
VECTORS = 24
SOURCE = "cfdd03f241400ff9dc045370540204013d65fb99"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def fixture(p):
    p.mkdir()
    rng = random.Random(340947)
    n, m = 96, 24
    matrix = [[int(rng.random()<.22+(j%7)*.06)+int(rng.random()<.22+(j%7)*.06)
               for j in range(m)] for i in range(n)]
    fam = [(str(i+1),"i"+str(i+1)) for i in range(n)]
    (p/"test.fam").write_text("".join(f"{f} {i} 0 0 0 -9\n" for f,i in fam))
    (p/"test.bim").write_text("".join(f"1\tv{j+1}\t0\t{j+1}\tA\tC\n" for j in range(m)))
    (p/"doses.txt").write_text("".join(" ".join(map(str,r))+"\n" for r in matrix))
    data=bytearray(b"\x6c\x1b\x01")
    for j in range(m):
        for i in range(0,n,4):
            data.append(sum([0,2,3][matrix[i+k][j]] << (2*k) for k in range(4)))
    (p/"test.bed").write_bytes(data)
    y=[]; cov=[]
    for i, (f,iid) in enumerate(fam):
        trait=math.sin(i*.73)+.17*matrix[i][7]*matrix[i][4]-.09*matrix[i][6]+rng.gauss(0,.53)
        value="NA" if i==3 else "-9" if i==n-2 else "0" if i==11 else format(trait,".17g")
        y.append(f"{f} {iid} {value}\n")
        cov.append(f"{f} {iid} {1 if i%3==0 else 0} "+("NA" if i==9 else format(math.cos(i*.17),".17g"))+"\n")
    (p/"y.txt").write_text("FID IID trait\n"+"".join(y))
    (p/"c.txt").write_text("FID IID X1 X2\n"+"".join(cov))
    (p/"one.txt").write_text("1\n"*m)
    (p/"partition.txt").write_text("".join(" ".join(str(int(j%3==b)) for b in range(3))+"\n" for j in range(m)))


def prepare(a):
    p=a.work.resolve()
    fixture(p)
    with (p/"probes.tsv").open("xb") as out:
        subprocess.run([a.exporter.resolve(), p/"test.fam",str(SEED),str(VECTORS)],stdout=out,check=True)
    env=dict(os.environ,TZ="UTC",LD_PRELOAD=str(a.clock.resolve()),FAKETIME="2000-01-01 00:00:00",
             FAKETIME_ONLY_CMDS="GENIE_GxG",FAKETIME_DONT_FAKE_MONOTONIC="1",OPENBLAS_NUM_THREADS="1")
    for case,(annot,chosen,f,adj,fixed) in CASES.items():
        output=p/(case+".original")
        command=[a.binary.resolve(),"-g",p/"test","-p",p/"y.txt","-annot",p/annot,
                 "-gxgbin",str(chosen),"-snp",str(f),"-k",str(VECTORS),"-jn","6","-o",output]
        if adj: command.extend(["-c",p/"c.txt"])
        if fixed: command.insert(1,"-fixed")  # a trailing valueless flag is ignored by cfdd03f
        with (p/(case+".log")).open("xb") as log:
            subprocess.run(command,env=env,stdout=log,stderr=log,check=True)
        for mode in ("exact","probes"):
            oracle=Path(__file__).with_name("native_reference.R").resolve()
            args=[p/"doses.txt",p/"y.txt",p/annot,str(chosen),str(f),p/"probes.tsv" if mode=="probes" else "exact",
                  p/"c.txt" if adj else "none",str(fixed).lower()]
            with (p/(case+"-"+mode+".tsv")).open("xb") as out:
                subprocess.run(["Rscript","--vanilla",oracle,*args],stdout=out,check=True,
                               env={**os.environ,"OPENBLAS_NUM_THREADS":"1"})


def read_original(path):
    out=[]
    for ln in path.read_text().splitlines():
        found=re.fullmatch(r"sigma\^2_(\d+):\s+(\S+) se:\s+(\S+)",ln)
        if not found or int(found[1])!=len(out):
            raise ValueError("Malformed original record: "+ln)
        out.append(dict(vc=float(found[2]),se=float(found[3])))
    return out


def compare(left,right,tolerance):
    if len(left)!=len(right): raise ValueError("component count mismatch")
    fields={}
    for key in ("vc","se"):
        diffs=[]; undefined=0
        for x,y in zip(left,right):
            a=float("nan") if x[key] in ("NA","NaN") else float(x[key])
            b=float("nan") if y[key] in ("NA","NaN") else float(y[key])
            if math.isnan(a) and math.isnan(b): undefined+=1;continue
            if not math.isfinite(a) or not math.isfinite(b) or abs(a-b)>tolerance*max(1,abs(a),abs(b)):
                raise ValueError(f"{key}: {a} versus {b}")
            diffs.append(abs(a-b))
        fields[key]=dict(finite=len(diffs),undefined=undefined,max_abs=max(diffs,default=0.))
    return fields


def qualify(a):
    p=a.work.resolve();out=a.out.resolve();out.mkdir()
    report=dict(status="PASS",jar_sha256=sha(a.jar),source_commit=SOURCE,controlled_clock_seed=SEED,
                original_random_vectors=VECTORS,observed_phenotypes=94,samples=96,background_variants=24,
                numerical_oracle_sha256=sha(Path(__file__).with_name("native_reference.R")),cases={})
    for name,(annot,bin_,f,adj,fixed) in CASES.items():
        original=read_original(p/(name+".original"))
        for mode in ("probes","exact"):
            case=name+"-"+mode
            target=out/case
            cmd=["java","-jar",a.jar.resolve(),"fame","fit","--bfile",p/"test","--phenotypes",p/"y.txt",
                 "--sample-key","fid-iid","--annotation",p/annot,"--gxg-bin",str(bin_),"--variant","v"+str(f),"--out",target]
            if mode=="probes":cmd.extend(["--trace-vectors",p/"probes.tsv"])
            if adj:cmd.extend(["--covariates",p/"c.txt"])
            if fixed:cmd.extend(["--fixed-focal","true"])
            with (out/(case+".log")).open("xb") as log:
                subprocess.run(cmd,stdout=log,stderr=log,check=True)
            native=rows(target/"components.tsv");oracle=rows(p/(case+".tsv"))
            assert [r["component"] for r in native]==[r["component"] for r in oracle]
            item=dict(rows=len(native),native_dense_R=compare(native,oracle,2e-8),
                      native_sha256=sha(target/"components.tsv"),dense_R_sha256=sha(p/(case+".tsv")))
            if mode=="probes":
                item.update(native_original=compare(native,original,5.1e-6),original_sha256=sha(p/(name+".original")))
            report["cases"][case]=item
    (out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="mode",required=True)
    pre=sub.add_parser("prepare")
    for opt in ("work","exporter","binary","clock"):pre.add_argument("--"+opt,required=True,type=Path)
    qual=sub.add_parser("qualify")
    for opt in ("work","out","jar"):qual.add_argument("--"+opt,required=True,type=Path)
    args=parser.parse_args()
    (prepare if args.mode=="prepare" else qualify)(args)
