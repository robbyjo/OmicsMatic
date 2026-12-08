"""Run the original and packaged detectors and quantifiers on the same measured human inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import time
from original_initial import ROOT,RUNS
from original_resources import sha

JAR="7e99dede62783c19a3769c511b9f83cde50cd380c603fe9c21cf8d711db1193c"
PROFILES=("treated","untreated","supplied","no-fsj","strand1","strand2","correction",
          "bundled-high","standalone-high","standalone-low","standalone-none")
def wait_for(path,may_be_empty=False):
    until=time.monotonic()+3600
    while not(path.is_file() and (may_be_empty or path.stat().st_size>0)):
        if time.monotonic()>until:raise TimeoutError(str(path))
        time.sleep(4)
def setup(d,name,jar):
    direct=d/"direct";quant=ROOT/"bin/omicsmatic-ciriquant";ref=d/"test_data/quant"
    s=RUNS[1] if name in ("untreated","correction") else RUNS[0]
    initial=direct/s
    if name.startswith(("bundled-","standalone-")):
        script=ROOT/("standalone/CIRI2.pl" if name.startswith("standalone") else "lib/python2.7/site-packages/libs/CIRI2.pl")
        wait_for(direct/"measured.ciri")
        level=name.rsplit("-",1)[1]
        return "detect",dict(sam=direct/"observed.sam",reference=ref/"chr1.fa",annotation=ref/"chr1.gtf",ciri2=script,stringency=level,threads="2")
    o={"left":d/"observed"/(s+"_1.fq.gz"),"right":d/"observed"/(s+"_2.fq.gz"),"config":d/"chr1.yml","prefix":s,"threads":"6"}
    if name not in ("treated","untreated"):
        wait_for(initial/(s+".gtf"))
        o.update(bed=initial/(s+".bed"),bam=initial/"align"/(s+".sorted.bam"))
        if name=="no-fsj":o.update({"no-fsj":"true","no-gene":"true"})
        if name.startswith("strand"):o["library-type"]=name[-1]
        if name=="correction":
            o["rnaser"]=direct/RUNS[0]/(RUNS[0]+".gtf");wait_for(o["rnaser"])
    return "quantify",o

def run(d,jar,name):
    family,opts=setup(d,name,jar);outdir=d/("packaged" if jar else "independent");outdir.mkdir(exist_ok=True)
    target=outdir/name
    if target.exists():raise FileExistsError(target)
    if jar:
        cmd=["java","-jar",str(jar),"ciri",family+"-original","--out",str(target)]
        for k,v in opts.items():cmd+=["--reference-config" if k=="config" else "--"+k,str(v)]
    elif family=="detect":
        target.mkdir()
        cmd=["/usr/bin/perl",str(opts["ciri2"]),"-I",str(opts["sam"]),"-F",str(opts["reference"]),"-A",str(opts["annotation"]),"-T","2",
             "-O",str(target/"calls.ciri"),"-G",str(target/"detection.log"),{"high":"-high","low":"-low","none":"-0"}[opts["stringency"]],"-U","10","-S","200000"]
    else:
        cmd=[str(ROOT/"bin/omicsmatic-ciriquant"),"-o",str(target)]
        mapping={"left":"-1","right":"-2","threads":"-t","prefix":"-p","rnaser":"--RNaseR","library-type":"-l"}
        for k,v in opts.items():
            cmd.append(mapping.get(k,"--"+k))
            if k not in ("no-fsj","no-gene"):cmd.append(str(v))
    with (outdir/(name+".log")).open("w") as fh:
        status=subprocess.run(cmd,cwd=outdir,stdout=fh,stderr=fh,timeout=7200).returncode
    (outdir/(name+".exit")).write_text(str(status)+"\n")
    return name,status
def main():
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--jar",type=Path);p.add_argument("--threads",type=int,default=3);p.add_argument("profiles",nargs="*")
    args=p.parse_intermixed_args();d=args.stage.resolve()
    if args.jar:
        until=time.monotonic()+600
        while not args.jar.is_file() or sha(args.jar)!=JAR:
            if time.monotonic()>until:raise TimeoutError("JAR SHA256 mismatch")
            time.sleep(5)
    profiles=args.profiles or PROFILES
    assert all(s in PROFILES for s in profiles)
    with ThreadPoolExecutor(args.threads) as pool:
        fs=[pool.submit(run,d,args.jar,s) for s in profiles]
        for f in fs:print(*f.result(),flush=True)
if __name__=="__main__":main()
