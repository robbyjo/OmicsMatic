"""Compare the tagged HyPrColoc R implementation with its packaged original adapter."""
import argparse,csv,hashlib,json,os,subprocess
from pathlib import Path

DIRECT=r"""
a<-commandArgs(TRUE);d<-a[1];mode<-a[2];options(digits=17)
suppressPackageStartupMessages(library(hyprcoloc))
tab<-function(m,n,f){x<-data.frame(axes=rownames(m),m,check.names=FALSE);names(x)[1]<-n;write.table(x,file.path(d,f),sep="\t",quote=FALSE,row.names=FALSE)}
readm<-function(f)as.matrix(read.delim(file.path(d,f),row.names=1,check.names=FALSE))
opts<-list(snpscores=TRUE)
if(!mode %in% c("empirical","r002-align","r002-unbranched")){
 b<-test.betas;s<-test.ses;colnames(b)<-colnames(s)<-paste0("T",seq_len(ncol(b)))
 if(mode=="binary"){b<-b[,1:4];s<-s[,1:4];opts$binary.outcomes<-c(0,0,1,1);opts$uniform.priors<-TRUE;opts$reg.thresh<-opts$align.thresh<-.75}
 if(mode=="no-signal"){b<-b[1:60,1:3];s<-s[1:60,1:3]}
 if(mode=="correlated"){
   i<-seq(which(rownames(b)=="rs11591147")-10,length.out=21);b<-b[i,1:3];s<-s[i,1:3]
   tr<-colnames(b);ids<-rownames(b);cor<-matrix(.15,3,3,dimnames=list(tr,tr));diag(cor)<-1
   ov<-matrix(.7,3,3,dimnames=list(tr,tr));diag(ov)<-1
   ld<-test.ld[i,i];dimnames(ld)<-list(ids,ids)
   tab(cor,"trait","trait-cor.tsv");tab(ov,"trait","sample-overlap.tsv");tab(ld,"variant","ld.tsv")
   opts$ld.matrix<-readm("ld.tsv");opts$trait.cor<-readm("trait-cor.tsv");opts$sample.overlap<-readm("sample-overlap.tsv")
 }
 tab(b,"variant","betas.tsv");tab(s,"variant","ses.tsv")
}
if(mode=="r002-align")opts$bb.selection<-"align"
if(mode %in% c("correlated","empirical","r002-unbranched"))opts$bb.alg<-FALSE
if(mode=="empirical")opts$binary.outcomes<-rep(1L,ncol(readm("betas.tsv")))
b<-readm("betas.tsv");s<-readm("ses.tsv")
z<-do.call(hyprcoloc::hyprcoloc,c(list(effect.est=b,effect.se=s,trait.names=colnames(b),snp.id=rownames(b)),opts))
write.table(z$results,file.path(d,"direct.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
v<-z$snpscores;if(!is.null(v)&&!is.list(v))v<-list(v)
sc<-data.frame(iteration=integer(),variant=character(),probability=numeric())
for(i in seq_along(v))if(length(v[[i]]))sc<-rbind(sc,data.frame(iteration=i,variant=if(is.null(names(v[[i]])))rownames(b) else names(v[[i]]),probability=as.numeric(v[[i]])))
write.table(sc,file.path(d,"direct-scores.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
"""
def tab(p):
    with p.open(newline="",encoding="utf8") as stream: return list(csv.DictReader(stream,delimiter="\t"))

def run(args):
    assert hashlib.sha256(args.jar.read_bytes()).hexdigest()==args.sha256
    report={}
    env={**os.environ,"R_LIBS_USER":str(args.library),"OPENBLAS_NUM_THREADS":"1"}
    for case in args.cases.split(","):
        d=args.stage/case
        d.mkdir(parents=True,exist_ok=True)
        extra={"r002-align":["--selection","align"],"r002-unbranched":["--branch-bound","false"],"default":[],"no-signal":[],"binary":["--binary-traits","T3,T4","--uniform-priors","true","--reg-threshold",".75","--align-threshold",".75"],"correlated":["--branch-bound","false","--ld",str(d/"ld.tsv"),"--trait-cor",str(d/"trait-cor.tsv"),"--sample-overlap",str(d/"sample-overlap.tsv")],"empirical":["--branch-bound","false","--binary-traits","I9_CHD,I9_HYPTENS,E4_HYPERLIPNAS"]}[case]
        p=d/"normal"
        for label,cmd in [("direct",["Rscript","--vanilla","-e",DIRECT,str(d),case]),("packaged",["java","-jar",str(args.jar),"hyprcoloc","fit-original","--betas",str(d/"betas.tsv"),"--ses",str(d/"ses.tsv"),"--r-library",str(args.library),"--snp-scores","true",*extra,"--out",str(p),"--no-config","--no-log"])]:
            r=subprocess.run(cmd,capture_output=True,text=True,env=env)
            (d/(label+".log")).write_text(r.stdout+r.stderr)
            if r.returncode: raise ValueError((case,label,r.returncode,(r.stdout+r.stderr)[-1400:]))
        a,b=tab(d/"direct.tsv"),tab(p/"results.tsv")
        assert a==b,(case,a,b)
        u,v=tab(d/"direct-scores.tsv"),tab(p/"snp-scores.tsv")
        assert len(u)==len(v)
        dif=[]
        for x,y in zip(u,v):
            assert (x["iteration"],x["variant"])==(y["iteration"],y["variant"])
            dif.append(abs(float(x["probability"])-float(y["probability"])))
        assert max(dif,default=0)<2e-14
        data=tab(d/"betas.tsv")
        report[case]={"variants":len(data),"traits":len(data[0])-1,"iterations":len(a),"cluster_rows_identical":True,"candidate_snps":[z.get("candidate_snp") for z in a],"posterior_probabilities":[z.get("posterior_prob") for z in a],"snp_scores":len(dif),"max_absolute_score_error":max(dif,default=0),"warnings":(p/"original-warnings.txt").read_text().splitlines() if (p/"original-warnings.txt").exists() else []}
    args.report.write_text(json.dumps({"package_sha256":args.sha256,"original_version":"1.0","cases":report},indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("jar","stage","library","report"):p.add_argument("--"+k,type=lambda v:Path(v).resolve(),required=True)
    p.add_argument("--sha256",required=True)
    p.add_argument("--cases",default="default,binary,no-signal,correlated,empirical")
    run(p.parse_args())
