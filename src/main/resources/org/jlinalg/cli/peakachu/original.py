"""Call the installed original Peakachu 2.3 console script on validated inputs."""
import argparse
import contextlib
import hashlib
from importlib import metadata
import math
from pathlib import Path
import random
import re
import runpy
import sys
import sysconfig

def missing(message):
    print(message,file=sys.stderr)
    raise SystemExit(3)

def table(path,columns,rows):
    with path.open("w",encoding="utf-8",newline="\n") as f:
        print(*columns,sep="\t",file=f)
        for row in rows:print(*row,sep="\t",file=f)

def bedpe(path,res,scored):
    n=0
    with path.open(encoding="utf8") as f:
        for n,line in enumerate(f,1):
            x=line.rstrip("\r\n").split("\t")
            if len(x)<(8 if scored else 6):raise ValueError(f"Short BEDPE row {n}")
            c,s,e,d,t,u=x[:6];i,j,k,m=map(int,[s,e,t,u])
            if min(i,k)<0 or i>=j or k>=m or c!=d or not c:raise ValueError(f"Invalid cis intervals in row {n}")
            if scored:
                prob,signal=map(float,x[6:8])
                if j!=i+res or m!=k+res or i%res or k%res or not 0<=prob<=1 or not math.isfinite(signal):
                    raise ValueError(f"Invalid scored interval, probability or raw signal in row {n}")
    return n

def main():
    p=argparse.ArgumentParser()
    p.add_argument("op");p.add_argument("out",type=Path)
    for key in ("map","weight","chromosome","model","scores","positives"):p.add_argument("--"+key)
    for key in ("resolution","lower","upper","width","nproc","min-distance","seed"):p.add_argument("--"+key,type=int)
    p.add_argument("--minimum-prob",type=float);p.add_argument("--threshold",type=float)
    a=p.parse_args();dest=a.out
    try:
        import numpy,scipy,cooler,sklearn,joblib,numba
        version=metadata.version("peakachu")
    except (ImportError,metadata.PackageNotFoundError,OSError) as e:missing("Peakachu dependency unavailable: "+str(e))
    if version!="2.3":missing("Expected original Peakachu 2.3; found "+version)
    cli=Path(sysconfig.get_path("scripts"))/"peakachu"
    if not cli.is_file():missing("The original Peakachu console script is missing in this Python environment")
    components=("peakachu","numpy","scipy","cooler","scikit-learn","joblib","numba","pandas","h5py")
    table(dest/"runtime.tsv",("component","version"),[("python",sys.version.split()[0])]+[(x,metadata.version(x)) for x in components])
    if a.map:
        src=cooler.Cooler(a.map)
        if src.binsize is None or (a.resolution is not None and a.resolution!=src.binsize):
            raise ValueError(f"--resolution must match the Cooler fixed bin width of {src.binsize}")
        if a.weight and a.weight!="raw" and a.weight not in src.bins().columns:raise ValueError("Missing Cooler weight column "+a.weight)
        if a.chromosome and a.chromosome not in src.chromnames:raise ValueError("Chromosome absent from Cooler: "+a.chromosome)
    if a.seed is not None:numpy.random.seed(a.seed);random.seed(a.seed)
    if a.op=="score-original":
        args=["score_chromosome","-p",a.map,"-r",str(a.resolution),"-C",a.chromosome,
              "--clr-weight-name",a.weight,"-m",a.model,"-l",str(a.lower),"-u",str(a.upper),
              "--minimum-prob",str(a.minimum_prob),"-O",str(dest/"scores.bedpe")]
    elif a.op=="train-original":
        if len(src.chromnames)<2 or any(not re.fullmatch(r"[A-Za-z0-9_.-]+",x) for x in src.chromnames):
            raise ValueError("Held-out training needs at least two safe chromosome identifiers")
        if not bedpe(Path(a.positives),a.resolution,False):raise ValueError("No positive training rows")
        args=["train","-p",a.map,"-r",str(a.resolution),"-b",a.positives,"-w",str(a.width),
              "--nproc",str(a.nproc),"--clr-weight-name",a.weight,"-O",str(dest/"models")]
    elif a.op=="depth-original":args=["depth","-p",a.map,"--min-dis",str(a.min_distance)]
    elif a.op=="pool-original":
        bedpe(Path(a.scores),a.resolution,True)
        args=["pool","-i",a.scores,"-r",str(a.resolution),"-t",str(a.threshold),"-o",str(dest/"loops.bedpe")]
    else:raise ValueError("Unknown original operation")
    sys.argv=[str(cli),*args];log=dest/"command.log"
    with log.open("w",encoding="utf8") as f,contextlib.redirect_stdout(f):runpy.run_path(str(cli),run_name="__main__")
    if a.op in ("score-original","pool-original"):
        name="scores.bedpe" if a.op=="score-original" else "loops.bedpe"
        count=bedpe(dest/name,a.resolution,True)
        table(dest/"count.tsv",("file","rows"),[(name,count)])
        if not count:(dest/"upstream-warnings.txt").write_text("Original Peakachu retained zero records. Review the map, normalization, model and cutoff.\n")
    elif a.op=="train-original":
        rows=[]
        for model in sorted((dest/"models").glob("*.pkl")):
            h=hashlib.sha256()
            with model.open("rb") as f:
                for b in iter(lambda:f.read(1<<20),b""):h.update(b)
            rows.append((model.stem,model.name,model.stat().st_size,h.hexdigest()))
        if not rows:raise ValueError("No held-out forest produced. Inspect the labels and chromosome coverage.")
        table(dest/"models.tsv",("held_out_chromosome","filename","bytes","sha256"),rows)
        warnings=[l for l in log.read_text().splitlines() if "failed to gather fts" in l]
        if warnings:(dest/"upstream-warnings.txt").write_text("\n".join(warnings)+"\n",encoding="utf8")
    else:
        lines=log.read_text().splitlines()
        labels=("num of intra reads in your data:","num of intra reads in a human with matched sequencing coverage:","suggested model:")
        values=[next(s[len(label):].strip() for s in lines if s.startswith(label)) for label in labels]
        table(dest/"depth.tsv",("intra_reads","human_matched_reads","suggested_model"),[values])

if __name__=="__main__":main()
