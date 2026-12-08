"""Reference-phase the deposited P180 Armenian WGS panel on GRCh37 using chromosome-specific public references."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import time
import urllib.request
import zipfile


def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def run(args,**kwargs):
    return subprocess.run([str(x) for x in args],check=True,**kwargs)


def bcf(opts):
    run(["bcftools",*opts])


def pipe(cmds):
    previous=None
    jobs=[]
    for cmd in cmds:
        child=subprocess.Popen(list(map(str,cmd)),stdin=previous,stdout=subprocess.PIPE if cmd!=cmds[-1] else None)
        if previous is not None:previous.close()
        jobs.append(child)
        previous=child.stdout
    for job in reversed(jobs):
        if job.wait():raise RuntimeError("command failed: "+repr(job.args))


def shared(root,source):
    refs=root/"refs"
    soft=root/"software"
    refs.mkdir(exist_ok=True)
    soft.mkdir(exist_ok=True)
    rec=json.loads((refs/"STUDY-REFERENCES.json").read_bytes())
    def restore(r):
        name=r["restore"][-1]
        if name.startswith("phase3-"):return
        p=refs/name
        if not p.exists():run(["gcloud","storage","cp",r["uri"]+"#"+str(r["generation"]),p])
        assert p.stat().st_size==r["bytes"] and digest(p)==r["sha256"]
    with ThreadPoolExecutor(4) as workers:list(workers.map(restore,rec["new_public_objects"]))
    for f in sorted(refs.glob("*.tar.bz2")):
        with tarfile.open(f) as t:t.extractall(soft,filter="tar")
    assert digest(source)=="cea47166ad98c50366324cc14e90946ab5f8d963460f9b25837eb0427e7f8e9a"
    allsites=root/"target-all.bcf"
    if not allsites.with_suffix(".bcf.csi").exists():
        pipe([["bcftools","view","-m2","-M2","-v","snps",source,"-Ou"],
              ["bcftools","annotate","-x","^FORMAT/GT","-Ou"],["bcftools","sort","-Ou"],
              ["bcftools","norm","-d","exact","-Ou"],
              ["bcftools","annotate","--set-id","%CHROM:%POS:%REF:%ALT","-Ou"],
              ["bcftools","+fill-tags","-Ou","--","-t","F_MISSING,HWE,MAF"],
              ["bcftools","view","-i","F_MISSING<=0.01 && HWE>=0.000001 && MAF>=0.001","-Ob","-o",allsites]])
        bcf(["index",allsites])
    return allsites


def phase(root,source,prior,c,public_refs):
    w=root/("phase"+str(c))
    w.mkdir(exist_ok=True)
    receipt=w/"phase.json"
    if receipt.exists():return
    with zipfile.ZipFile(root/"refs/plink.GRCh37.map.zip") as z:
        w.joinpath("plink.map").write_bytes(z.read("plink.chr%d.GRCh37.map"%c))
    with (w/"plink.map").open() as f,(w/"shapeit.map").open("w") as m:
        m.write("pos chr cM\n")
        for line in f:
            chrom,_,cm,pos=line.split()
            m.write(f"{pos} {chrom} {cm}\n")
    target=w/"target.bcf"
    if not target.with_suffix(".bcf.csi").exists():
        bcf(["view","-r",c,source,"-Ob","-o",target])
        bcf(["index",target])
    output=w/"phased.bcf"
    priorfile=prior/("phase"+str(c))/"arm-phased.bcf"
    if c in (1,4,15,22) and priorfile.is_file():
        shutil.copyfile(priorfile,output)
        origin={"previous_verified_1000G_phase":True,"source_sha256":digest(priorfile)}
    else:
        pos=w/"positions.tsv"
        with pos.open("w") as p:run(["bcftools","query","-f","%CHROM\t%POS\n",target],stdout=p)
        url=f"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
        ref=w/"public-reference-sites.bcf"
        rec=w/"stream.json"
        if not rec.exists() and c in public_refs:
            pin=public_refs[c];origin=pin["origin"]
            assert origin["source"]==url
            run(["gcloud","storage","cp",pin["uri"]+"#"+str(pin["generation"]),ref])
            assert digest(ref)==pin["sha256"]==origin["selected_reference_sha256"] and ref.stat().st_size==pin["bytes"]
            bcf(["index","-f",ref])
            rec.write_text(json.dumps(origin))
        if not rec.exists():
            for attempt in range(3):
                h=hashlib.sha256()
                n=0
                with urllib.request.urlopen(url,timeout=180) as stream, subprocess.Popen(
                    ["bcftools","view","-T",str(pos),"-m2","-M2","-v","snps","-Ob","-o",str(ref)],stdin=subprocess.PIPE) as b:
                    while block:=stream.read(1024*1024):
                        h.update(block)
                        n+=len(block)
                        b.stdin.write(block)
                    b.stdin.close()
                    if b.wait():raise RuntimeError("bcftools failed while streaming the 1000 Genomes reference")
                    expected=stream.headers.get("Content-Length")
                if not expected or n==int(expected):break
                time.sleep(2)
            else:raise IOError("incomplete original reference stream")
            bcf(["index","-f",ref])
            rec.write_text(json.dumps({"source":url,"input_sha256":h.hexdigest(),"input_bytes":n,"selected_reference_sha256":digest(ref)}))
        origin=json.loads(rec.read_bytes())
        assert digest(ref)==origin["selected_reference_sha256"]
        shared=w/"matched.bcf";refmatched=w/"reference.bcf"
        for side,path in [(1,shared),(2,refmatched)]:
            bcf(["isec","-n=2","-w"+str(side),"--collapse","none","-Ob","-o",path,target,ref])
            bcf(["index","-f",path])
        soft=root/"software"
        env=dict(os.environ,LD_LIBRARY_PATH=str(soft/"lib"))
        with (w/"shapeit.stdout").open("w") as log:
            run([soft/"bin/SHAPEIT5_phase_common","--input",shared,"--reference",refmatched,"--map",w/"shapeit.map","--region",c,
                 "--thread",1,"--seed",15052011,"--output",output,"--log",w/"phase.log"],stdout=log,stderr=subprocess.STDOUT,env=env)
    bcf(["index","-f",output])
    people=subprocess.check_output(["bcftools","query","-l",output],text=True).splitlines()
    count=int(subprocess.check_output(["bcftools","index","-n",output],text=True))
    assert len(people)==36 and count>1000
    receipt.write_text(json.dumps({"chromosome":c,"samples":len(people),"phased_sites":count,"phased_sha256":digest(output),"reference":origin},indent=2)+"\n")
    print("Finished chromosome",c,count,flush=True)


if __name__=="__main__":
    a=ArgumentParser(description=__doc__)
    for opt in ["root","genotypes","prior-phased"]:a.add_argument("--"+opt,type=Path,required=True)
    a.add_argument("--reference-manifest",type=Path,help="Optional verified public Phase 3 reference subset storage manifest")
    a.add_argument("--threads",type=int,default=6)
    a.add_argument("--chromosomes",default="1,4,15,22,21,20,19,18,17,16,14,13,12,11,10,9,8,7,6,5,3,2")
    args=a.parse_args()
    root=args.root.resolve()
    target=shared(root,args.genotypes.resolve())
    public_refs={}
    if args.reference_manifest:
        import re
        for row in json.loads(args.reference_manifest.read_bytes())["new_public_references"]:
            m=re.fullmatch(r"phase3/chr(\d+)\.selected\.bcf",row["name"])
            if m:public_refs[int(m[1])]=row
    with ThreadPoolExecutor(args.threads) as workers:
        list(workers.map(lambda c:phase(root,target,args.prior_phased,c,public_refs),map(int,args.chromosomes.split(","))))
