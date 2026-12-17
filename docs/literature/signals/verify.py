# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the packaged commands and compare with direct SIGNALS 0.10.0 calls."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

REVISION = "73f877382562b0a981e9418f3371163f6bf46a9f"
PINS = dict(line.split() for line in """R/callHSCN.R b8db73288fcf5effeaad662f415dbd485a0f1d4892f8133f4d6dea4ea40de584
R/callASCN.R 64db78a337b655c341d186d7e82d138f839fefd85c562b64c86bbd4f2a9018fc
R/util.R 818107eac87c2e732c59f6a63174a0c16a86543b1e3aca46abd7166ca7315b8d
R/combinedata.R 91ca336861a73b999a87316eb26924816a6316500b873768007b3cf89eeeedd3
R/clustering.R 8f54b2eefee9c3383b8c6d2eacf8de9f70511184fc38aa08ce7020163f70bd45
R/col_palettes.R 413059066886687c2e207f3f9f96e0247335b8e29964761b3129f097e6bb39e1
R/plotting.R 807e2b052877a167f11b4659921f2c38ee3f596d0ce78d38c92b37aefc28189d
R/viterbi.R e3e99a3c5d4e42cf427873a141bc3b4d2a342b7de9df21eab2833ddb22295549
R/print.methods.R aaa99946c5fbb1c40f4dbf5da84f0644cc6fec45eeb850fce2d1777f4127fe42
data/cytoband_map.rda 2d53a10633963a19b250eb0b48dbc54f96bd38eecb54de8ce4caa267ec4a4a16
data/hg19chrom_coordinates.rda 3334993938f656d39c4a0e0afc19b86aadcf2102851cddf9439bb17ec6585016
R/sysdata.rda 59cf75501715eb2836a7b9248797e191fbbc9c1201f377f6dbcb8db3e7f32c89
data/hg19_chrlength.rda eca3a8d853d943f1dd06214c9034801b8b6ddbd5e3c410c3527f52a6610c6f63""".splitlines())
REFERENCE = r"""args <- commandArgs(trailingOnly=TRUE)
library(magrittr)
library(dplyr)
library(data.table)
library(ggplot2)
setDTthreads(1)
for (f in c("callHSCN","callASCN","combinedata","viterbi","util","clustering","plotting","print.methods","col_palettes"))
    source(file.path(args[1],"R",paste0(f,".R")))
load(file.path(args[1],"R/sysdata.rda"))
load(file.path(args[1],"data/cytoband_map.rda"))
load(file.path(args[1],"data/hg19_chrlength.rda"))
viterbi <- viterbiR
logspace_addcpp <- logspace_add
# Use data() from the original source directory for bundled arm coordinates.
data <- function(name,envir=parent.frame()) load(file.path(args[1],"data",paste0(name,".rda")),envir=envir)
x <- fread("phased.tsv",colClasses=list(character=c("cell_id","chr")))
x[,BAF:=alleleB/totalcounts]
for (self in c(0.95,0)) {
    y <- .callHaplotypeSpecificCN_(copy(x),maxCN=max(x$state),selftransitionprob=self,
        progressbar=FALSE,likelihood="binomial",viterbiver="R")
    fwrite(y,paste0("expected-",self,".tsv"),sep="\t",na="NA")
}
set.seed(1729)
b <- fread("bins.tsv",colClasses=list(character=c("cell_id","chr")))
h <- fread("hap.tsv",colClasses=list(character=c("cell_id","chr","hap_label")))
y <- callHaplotypeSpecificCN(b,h,mincells=4,progressbar=FALSE,ncores=1,viterbiver="R")
write <- function(x,file) fwrite(x,file,sep="\t",na="NA",eol="\n")
write(y$data,"calls.tsv")
write(y$haplotype_phasing,"phase.tsv")
write(y$qc_per_cell,"qc.tsv")
write(per_chrarm_cn(y$data),"arms.tsv")
write(data.frame(loherror=y$loherror,eps=y$eps),"model.tsv")
pdf("profile.pdf",width=9,height=5)
print(plotCNprofileBAF(y$data,tickwidth=20,cellid="c01",maxCN=4,pointsize=2.0,
    homolog=TRUE,font_size=8,line_size=0.25))
dev.off()
writeLines(c(R.version.string, vapply(c("data.table","dplyr","VGAM","uwot","ggplot2","GenomeInfoDb","GenomicRanges"),
    function(pkg) paste(pkg,packageVersion(pkg)),character(1))), "versions.txt")
"""


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(path):
    with path.open(encoding="utf8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def check(ok,message):
    if not ok:
        raise ValueError(message)


def fixture(d):
    import random
    rng=random.Random(155)
    with (d/'bins.tsv').open('w') as b, (d/'hap.tsv').open('w') as h:
        print("cell_id\tchr\tstart\tend\tstate\tcopy",file=b)
        print("cell_id\tchr\tstart\tend\thap_label\tallele0\tallele1\ttotalcounts",file=h)
        for cell in range(1,37):
            for chrom in [1,2]:
                for i in range(60):
                    state = (1 if cell<=16 else 3 if cell<=26 else 2) if chrom==1 else 2
                    start=i*500000+1
                    end=start+499999
                    key=[f'c{cell:02}',chrom,start,end]
                    print(*key,state,round(state+rng.gauss(0,0.064),5),file=b,sep="\t")
                    n=rng.randint(50,90)
                    p=0.02 if state==1 else rng.betavariate(90/state,90-90/state)
                    x=sum(rng.random()<p for _ in range(n))
                    if i%2:x=n-x
                    print(*key,f"h{chrom}_{i}",n-x,x,n,file=h,sep="\t")

    # Include changepoints, a final-bin reversal and zero states to exercise
    # the reference's local predecessor rule and post-decoding clamping.
    with (d/"phased.tsv").open("w", newline="") as f:
        print("cell_id\tchr\tstart\tend\tstate\tcopy\talleleA\talleleB\ttotalcounts", file=f)
        for cell in range(15):
            for chrom in [1,2,"X"]:
                for i in range(65):
                    state = rng.choice([0,1,2,3,4,5,6])
                    n = rng.randint(1,200)
                    x = rng.randint(0,n)
                    if i >= 63:
                        state, n, x = 2, 100, (0 if i == 63 else 100)
                    print(f"p{cell:02}",chrom,i*500000+1,(i+1)*500000,state,state,n-x,x,n,file=f,sep="\t")


def verify(args,d):
    up = args.source/"up"
    for name,sha in PINS.items():
        check(digest(up/name)==sha,"Restore the pinned source file "+name)
    r = (os.environ.get("OMICSMATIC_TEST_RSCRIPT") or shutil.which("Rscript") or
         "C:/Program Files/R/R-4.6.1/bin/Rscript.exe")
    check(Path(r).is_file(),"Set OMICSMATIC_TEST_RSCRIPT to the Rscript executable")
    env = dict(os.environ,R_LIBS_USER=str(args.source/"lib"),LANGUAGE="en",LC_ALL="C",
               OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    fixture(d)
    (d/"reference.R").write_text(REFERENCE,encoding="utf8")
    def run(cmd,code=0):
        completed = subprocess.run(cmd,cwd=d,env=env,capture_output=True,timeout=600)
        text = (completed.stdout+completed.stderr).decode("utf8",errors="replace")
        check(completed.returncode==code,f"{cmd[0]} exit {completed.returncode}, expected {code}\n{text[-2500:]}")
        return text
    cli = [args.java,"-jar",args.jar,"signals"]
    run([r,"--vanilla","reference.R",up])
    native = {}
    for self in ("0.95","0"):
        dest = d/("java"+self)
        run(cli+["phased","--input","phased.tsv","--self",self,"--out",dest])
        expected = records(d/f"expected-{self}.tsv")
        actual = records(dest/"calls.tsv")
        check(len(actual)==len(expected)==2925,"Incorrect bin count")
        for i,(left,right) in enumerate(zip(expected,actual)):
            check(left.keys()==right.keys(),"State schema changed")
            for name in left:
                eq = (math.isclose(float(left[name]),float(right[name]),rel_tol=1e-13,abs_tol=1e-14)
                      if name in ("copy","BAF","state_BAF") else left[name]==right[name])
                check(eq,f"{self}/{i}/{name} expected {left[name]}, got {right[name]}")
        native[self] = dict(rows=len(actual),columns=len(actual[0]),sha256=digest(dest/"calls.tsv"))
    out = d/"call"
    call = cli+["call","--source",up,"--bins","bins.tsv","--haplotypes","hap.tsv",
                "--rscript",r,"--cell","c01","--seed","1729"]
    run(call+["--out",out])
    outputs = {}
    for name,n in (("calls",4320),("qc",36),("arms",72),("phase",120),("model",1)):
        file = name+".tsv"
        check(digest(d/file)==digest(out/file),f"Direct and wrapped SIGNALS differ for {file}")
        table = records(out/file)
        check(len(table)==n,"Unexpected dimensions of "+file)
        outputs[file] = dict(rows=n,columns=len(table[0]),sha256=digest(out/file))
    def pdf_sha(path):
        # R stamps CreationDate and ModDate. Keep all other bytes.
        pdf = re.sub(rb"D:\d{14}",b"D:00000000000000",path.read_bytes())
        check(pdf.startswith(b"%PDF-") and len(pdf)>3000,"Missing profile")
        return hashlib.sha256(pdf).hexdigest()
    pdf = pdf_sha(out/"profile.pdf")
    check(pdf==pdf_sha(d/"profile.pdf"),"Profile rendering changed")
    bad = d/"bad.tsv"
    bad.write_text("cell_id\tchr\nx\t1\n",encoding="utf8")
    for name,command,code in [
        ("missing",cli+["phased","--input","missing.tsv"],3),
        ("invalid",cli+["phased","--input",bad],2),
        ("absent-source",[d/"gone" if x==up else x for x in call],3),
        ("bad-counts",[bad if x=="hap.tsv" else x for x in call],2)
    ]:
        dest = d/name
        msg = run(command+["--out",dest],code)
        label = "SKIP3" if code==3 else "FAIL2"
        check(label in msg and label in (dest/"WARNINGS.md").read_text(encoding="utf8"),"No clear "+label)
        check(not (dest/"calls.tsv").exists() and not (dest/"profile.pdf").exists(),"Leaked result")
    result = json.loads((out/"analysis-status.json").read_text())
    check(result["status"] in ("completed","completed-with-warnings"),"No successful completion status")
    if "Warning" in (out/"signals.log").read_text(encoding="utf8",errors="replace"):
        check(result["status"]=="completed-with-warnings" and "signals.log" in (out/"WARNINGS.md").read_text(),
              "Missing upstream warning notice")
    return dict(jar_sha256=digest(args.jar),revision=REVISION,source_sha256=PINS,call_status=result["status"],
                r_versions=(d/"versions.txt").read_text().splitlines(),native_phased=native,
                direct_call=outputs,normalized_profile_sha256=pdf,
                diagnostics={"missing":3,"invalid":2,"absent-source":3,"bad-counts":2},
                synthetic_only=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("source","jar","java","out"):
        parser.add_argument("--"+field,type=lambda x: Path(x).resolve(),required=True)
    args = parser.parse_args()
    check(not args.out.exists(),"Choose a new --out JSON file")
    with TemporaryDirectory(dir=args.source,prefix="signals-test-") as scratch:
        report = verify(args,Path(scratch))
    with args.out.open("x",encoding="utf8") as output:
        json.dump(report,output,sort_keys=True,indent=2)
        output.write("\n")
    print("PASS: 5,850 phased bins, 4,320 two-pass calls, phasing, QC, arms, model, profile and diagnostics")
