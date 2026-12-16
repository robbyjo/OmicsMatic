"""Compare the project CLI with PEACOK 1.0.7 on the documented public apoeapoc cohort."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

DIRECT = r"""
args <- commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()))
options(digits=17)
suppressPackageStartupMessages(library(PEACOK))
stopifnot(as.character(packageVersion("PEACOK")) == "1.0.7")
load(args[2]); setwd(args[3])
d <- data.frame(age=apoeapoc$age, ad=as.integer(apoeapoc$y==2),
                sex2=as.integer(apoeapoc$sex==2),
                dosage=(apoeapoc$apoe.a1==4)+(apoeapoc$apoe.a2==4))
d$dominant <- as.integer(d$dosage>0); d$recessive <- as.integer(d$dosage==2)
d$missing_age <- d$age; d$missing_age[seq(1,nrow(d),by=13)] <- NA
write.table(d,"input.tsv",sep="\t",row.names=FALSE,quote=FALSE)
cases <- read.delim("cases.tsv",colClasses="character",na.strings=character(),check.names=FALSE)
for(i in seq_len(nrow(cases))) {
  s <- cases[i,]; g<-d[[s$genotype]]; y<-d[[s$outcome]]
  removed<-0
  if(s$match=="yes") {
    z<-suppressMessages(downsample.by.gender(data.frame(userID=seq_len(nrow(d)),is.female=as.logical(d$sex2)),
                       data.frame(userID=seq_len(nrow(d)),z=y),alpha=0.05,seed=1234))
    removed<-sum(!is.na(y)&is.na(z$z));y<-z$z
  }
  cn<-strsplit(s$covariates,",",fixed=TRUE)[[1]]
  cov<-d[cn];keep<-complete.cases(data.frame(y=y,g=g,cov))
  yy<-y[keep];gg<-g[keep];cc<-cov[keep,,drop=FALSE]
  if(s$family=="continuous") {
    up<-run.continuous(yy,gg,if(ncol(cc)) cc else NULL)
  } else {
    up<-run.logistic(yy,gg,if(ncol(cc)) cc else data.frame(geno=gg))
  }
  frame<-data.frame(y=yy,g=gg,cc)
  base<-if(s$family=="continuous") lm(y~.,data=frame) else glm(y~.,data=frame,family=binomial())
  coefrow<-coef(summary(base))["g",];stopifnot(abs(up$beta-coefrow[1])<1e-11,abs(up$se-coefrow[2])<1e-11,
    abs(up$p-coefrow[4])<1e-11)
  write.table(as.data.frame(up),paste0(s$case,".direct.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
  writeLines(as.character(removed),paste0(s$case,".removed"))
}
"""

CASES = [
    ("age-additive", "continuous", "age", "dosage", "sex2,ad", False),
    ("age-dominant", "continuous", "age", "dominant", "", False),
    ("age-recessive", "continuous", "age", "recessive", "sex2", False),
    ("ad-additive", "binary", "ad", "dosage", "age,sex2", False),
    ("ad-unadjusted", "binary", "ad", "dosage", "", False),
    ("ad-matched", "binary", "ad", "dosage", "age", True),
    ("ad-incomplete", "binary", "ad", "dosage", "missing_age,sex2", False),
]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def row(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 1
    return rows[0]


def run(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    with (out/"cases.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["case","family","outcome","genotype","covariates","match"])
        for name,family,y,g,cov,match in CASES:
            writer.writerow([name,family,y,g,cov,"yes" if match else "no"])
    driver = out/"direct.R"
    driver.write_text(DIRECT)
    subprocess.run([args.rscript,"--vanilla",driver,args.library.resolve(),args.apoe.resolve(),out],check=True)
    base = ["java","-jar",args.jar.resolve(),"peacok","associate-original","--input",out/"input.tsv",
            "--rscript",args.rscript,"--r-library",args.library.resolve(),"--no-config","--no-log"]
    result = {"jar_sha256":digest(args.jar),"apoeapoc_rda_sha256":digest(args.apoe),"cases":{},"diagnostics":{}}
    for name,family,y,g,cov,match in CASES:
        cmd = base + ["--outcome",y,"--genotype",g,"--family",family,"--out",out/name]
        if cov:
            cmd += ["--covariates",cov]
        if match:
            cmd += ["--sex","sex2","--seed","1234"]
        subprocess.run(cmd,check=True)
        expected = row(out/(name+".direct.tsv"))
        observed = row(out/name/"association.tsv")
        assert expected.keys()==observed.keys()
        diffs = []
        for k,v in observed.items():
            if v=="NA" or expected[k]=="NA":
                assert v==expected[k]
                continue
            assert math.isclose(float(v),float(expected[k]),rel_tol=5e-14,abs_tol=1e-14),(name,k,v,expected[k])
            diffs.append(abs(float(v)-float(expected[k])))
        with (out/name/"runtime.tsv").open() as f:
            runtime = dict(csv.reader(f,delimiter="\t"))
        assert int(runtime["matched_out_controls"])==int((out/(name+".removed")).read_text())
        result["cases"][name] = {"rows":int(observed["nSamples"]),"carriers":int(observed["nCases"]),
                                "matched_out":int(runtime["matched_out_controls"]),"max_abs_error":max(diffs),
                                "estimated_beta":float(observed["beta"]),"p":float(observed["p"])}
    for name,options,code in [("unavailable-version",["--expected-version","1.1.3"],3),
                              ("missing-library",["--r-library",str(out/"absent-lib")],3),
                              ("missing-runtime",["--rscript",str(out/"absent-Rscript")],3),
                              ("unknown-column",["--covariates","unavailable_column"],2),
                              ("rank-deficiency",["--covariates","sex2,dominant,recessive"],2)]:
        opt = base.copy()
        if options[0] in opt:
            index = opt.index(options[0]); del opt[index:index+2]
        cmd=opt+["--outcome","ad","--genotype","dosage","--family","binary","--out",out/name]+options
        got=subprocess.run(cmd,capture_output=True,text=True)
        assert got.returncode==code,(name,got.returncode,got.stderr)
        assert not (out/name/"association.tsv").exists()
        assert (out/name/"WARNINGS.md").is_file()
        result["diagnostics"][name]=got.returncode
    result["statistic_fields"]=len(CASES)*10
    (out/"verified.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","library","apoe","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    run(parser.parse_args())
