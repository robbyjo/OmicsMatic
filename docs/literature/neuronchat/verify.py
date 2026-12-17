"""Compare a packaged NeuronChat command to its tagged inference functions on synthetic data."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

SOURCE = {
    "NeuronChat_source_file.R": "92032463b3224708f63f49fb0f4af83c0de3aa3cb0a22335f5a43bd40cd2103e",
    "interactionDB_human.rda": "95224e1e8dcec3d4e93c80f14ecb9ebbb8bb8658b1156a7238fe82cca4d233c3",
}
ORACLE = r"""
a <- commandArgs(TRUE)
.libPaths(c(a[2],.libPaths()))
library(Matrix)
library(data.table)
setDTthreads(1L)
source(file.path(a[1],"NeuronChat_source_file.R"))
load(file.path(a[1],"interactionDB_human.rda"))
genes <- unique(unlist(lapply(interactionDB_human,function(x)c(x$lig_contributor,x$receptor_subunit))))
stopifnot(length(genes)==203L)
grp <- rep(c("Inh","Ast","Exc"),each=12L)
set.seed(52)
x <- matrix(sample(1:90,length(grp)*length(genes),TRUE),nrow=length(genes),
            dimnames=list(genes,paste0("cell",seq_along(grp))))
write <- function(x,name) write.table(x,name,quote=FALSE,sep="\t",row.names=FALSE)
fit <- function(mat,name,M){
  write(data.frame(cell=colnames(mat),group=grp,t(mat),check.names=FALSE),paste0(name,".tsv"))
  nc <- createNeuronChat(mat,DB="human",group.by=grp)
  set.seed(29)
  ans <- run_NeuronChat(nc,M=M)
  nm <- names(ans@net)
  tab <- data.frame(Interaction=rep(nm,each=9),
                    Sender=rep(rownames(ans@net[[1]]),times=3*length(nm)),
                    Receiver=rep(colnames(ans@net[[1]]),each=3,times=length(nm)),
                    Raw=unname(unlist(ans@net0)),P=unname(unlist(ans@pvalue)),Weight=unname(unlist(ans@net)))
  write(tab,paste0(name,".oracle"))
  write(data.frame(Ligand=c(ans@ligand.abundance),Target=c(ans@target.abundance)),paste0(name,".abundance"))
  write(data.frame(weight=c(net_aggregation(ans@net,"weight"))),paste0(name,".weight"))
  ans
}
full <- fit(x,"all",0)
genes <- c("GAD1","GAD2","SLC32A1","GABRA2","VIP","VIPR1","NPY","NPY1R","SST","SSTR1")
y <- x[genes,]
y[y<40] <- 0
y[c(1,2,3),grp=="Inh"] <- 500
y[4,grp=="Exc"] <- 500
y[5,grp=="Ast"] <- 400
y[6,grp=="Inh"] <- 400
y[9,] <- 0
left <- fit(y,"left",100)
right <- fit(y[,c(25:36,1:12,13:24)],"right",100)
for (mode in c("weight","weight_threshold")) {
  agg <- function(obj) {
    net <- if(mode=="weight") obj@net else obj@net["GABA_GABRA2"]
    net_aggregation(net,method=mode,cut_off=.05)
  }
  m <- agg(left)
  n <- agg(right)
  z <- n*(sum(m)/sum(n))-m
  write(data.frame(sender=rep(rownames(z),each=3),receiver=rep(colnames(z),3),diff=c(t(z))),mode)
}
"""

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))[1:]

def run(cmd,wd,rc=0):
    result = subprocess.run(cmd,cwd=wd,capture_output=True,timeout=600)
    if result.returncode != rc:
        raise RuntimeError((result.returncode,rc,(result.stdout+result.stderr)[-1200:]))

def compare(a,b,wd,report):
    assert len(a)==len(b)
    for expected,observed in zip(a,b):
        if expected=="NA":
            assert observed=="NA"
        else:
            error=abs(float(expected)-float(observed))
            assert error<=1e-12, (wd,observed,expected)
            report["max_error"]=max(report["max_error"],error)
        report["fields"]+=1

def verify(args,wd):
    for file,sha in SOURCE.items():
        assert digest(args.source/file)==sha
    (wd/"oracle.R").write_text(ORACLE,encoding="utf8")
    run([args.rscript,"--vanilla","oracle.R",args.source,args.library],wd)
    base=[args.java,"-jar",args.jar,"neuronchat"]
    infer=["infer","--source-file",args.source/"NeuronChat_source_file.R","--database",
           args.source/"interactionDB_human.rda","--rscript",args.rscript,"--library",args.library,"--seed","29"]
    report=dict(jar_sha256=digest(args.jar),source_sha256=SOURCE,synthetic_cells=36,interactions=190,
                fields=0,max_error=0,comparisons={},cases={})

    def cli(dest,options,rc=0):
        run([*base,*options,"--out",dest,"--no-config","--no-log"],wd,rc)
        folder=wd/dest
        assert json.loads((folder/"analysis-status.json").read_text())["exit_code"]==rc
        if rc:
            assert not list(folder.glob("*.tsv"))
            assert ("SKIP3" if rc==3 else "FAIL2") in (folder/"WARNINGS.md").read_text()
        return folder

    for name in ("all","left","right"):
        options=[*infer,"--input",name+".tsv"]
        if name=="all":
            options+=["--permutations","0"]
        folder=cli(name,options)
        rows=read(folder/"edges.tsv")
        oracle=read(wd/(name+".oracle"))
        assert len(rows)==len(oracle)==1710
        for obs,exp in zip(rows,oracle):
            assert obs[:3]==exp[:3]
            compare(exp[3:],obs[3:6],name,report)
        for table,ext,n in [("abundance.tsv",".abundance",570),("network.tsv",".weight",9)]:
            observed=read(folder/table)
            expected=read(wd/(name+ext))
            assert len(observed)==len(expected)==n
            for obs,exp in zip(observed,expected):
                compare(exp,obs[2:],name,report)
        report["cases"][name]=dict(edges=len(rows),nonzero=sum(float(x[5])>0 for x in rows),
                                   statuses=sorted(set(x[6] for x in rows)))
    for mode in ("weight","weight_threshold"):
        options=["compare","--matrix","left/edges.tsv","--matrix-b","right/edges.tsv"]
        if mode!="weight":
            options+=["--interaction","GABA_GABRA2"]
        folder=cli(mode+"-result",options)
        values=read(folder/"contrast.tsv")
        expected=read(wd/mode)
        assert len(values)==len(expected)==9
        for obs,exp in zip(values,expected):
            assert obs[:2]==exp[:2]
            compare(exp[2:],obs[-1:],mode,report)
        report["comparisons"][mode]=len(values)
    cli("missing",[*infer,"--input","absent.tsv"],3)
    (wd/"invalid.tsv").write_text("cell\tgroup\tVIP\tVIPR1\na\tX\t1\t1\na\tY\t1\t1\n")
    cli("invalid",[*infer,"--input","invalid.tsv"],2)
    report["exit_checks"]={"completed":0,"missing":3,"invalid":2}
    return report

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    for flag in ["source","library","jar","out"]:
        parser.add_argument("--"+flag,type=lambda x: Path(x).resolve(),required=True)
    args=parser.parse_args()
    with TemporaryDirectory(prefix="neuronchat-") as temp:
        report=verify(args,Path(temp))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,sort_keys=True,indent=2)
        f.write("\n")
    print(json.dumps(report))
