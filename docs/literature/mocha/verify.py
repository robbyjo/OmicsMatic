"""Check real local MoChA array calling and the study's published serial summaries."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

AUTHOR_FILES = {
    "PARPiCarbo_CH.Rmd": "41501aa6a64e2e14ef70379bc8f4e533cf8230a8c672cc2ae0061900d41c99a6",
    "mocha_df.minimum.csv": "9ad0aaa533cb12355730abd77e035d98fb496454aaad4fcee95678db797cf1ec",
    "mocha_timepoints.minimum.csv": "e2171be841ea147265be7d602abb561204a142a3a8706bf134d18b431cb8e724",
}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def run(args,cwd,expect=0):
    p=subprocess.run(args,cwd=cwd,capture_output=True,timeout=240)
    if p.returncode!=expect:
        raise RuntimeError(str(p.returncode)+" "+(p.stdout+p.stderr)[-1400:].decode(errors="replace"))
    return p.stdout

def cli(a,dest,path,options,expect=0):
    run([a.java,"-jar",a.jar,"mocha",*options,"--out",dest,"--no-config","--no-log"],path,expect)
    assert json.loads((path/dest/"analysis-status.json").read_text())["exit_code"]==expect
    if expect:
        assert ("SKIP3" if expect==3 else "FAIL2") in (path/dest/"WARNINGS.md").read_text()
        assert not list((path/dest).glob("*.tsv"))

def fixture():
    import random
    rng=random.Random(991488)
    head="""##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##INFO=<ID=ALLELE_A,Number=1,Type=Integer,Description="Array A allele">
##INFO=<ID=ALLELE_B,Number=1,Type=Integer,Description="Array B allele">
##INFO=<ID=GC,Number=1,Type=Float,Description="GC fraction">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased calls">
##FORMAT=<ID=BAF,Number=1,Type=Float,Description="B allele fraction">
##FORMAT=<ID=LRR,Number=1,Type=Float,Description="Log R ratio">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tneutral\tloss\tgain\tcontrol
"""
    rows=[]
    for i in range(7200):
        position=1000000+i*33000
        gc=rng.uniform(.32,.66)
        fields=[]
        for name in range(4):
            a,b=rng.randrange(2),rng.randrange(2)
            delta=shift=0
            if 20000000<=position<=85000000:
                delta=[.065,.065,.052,0][name]
                shift=[0,-.16,.16,0][name]
            baf=(a+b)*.5+(a-b)*delta+rng.gauss(0,.014)
            lrr=shift+rng.gauss(0,.072)+.12*(gc-.5)
            fields.append(f"{a}|{b}:{max(0,min(1,baf)):.5f}:{lrr:.5f}")
        rows.append(f"chr1\t{position}\ts{i}\tA\tC\t.\tPASS\tALLELE_A=0;ALLELE_B=1;GC={gc:.5f}\tGT:BAF:LRR\t"+"\t".join(fields))
    return (head+"\n".join(rows)+"\n").encode()

def check_plugin(a,d):
    (d/"array.vcf").write_bytes(fixture())
    run([a.bcftools,"view","--no-version","-Ob","-o","array.bcf","array.vcf"],d)
    run([a.bcftools,"index","array.bcf"],d)
    run([a.bcftools,"+mocha","--genome","GRCh38","--no-version","--calls","calls.tsv",
         "--stats","stats.tsv","--output-type","b","--output","direct.bcf","array.bcf"],d)
    opts=["call","--genome","GRCh38","--input",d/"array.bcf","--bcftools",a.bcftools]
    cli(a,"wrapped",d,opts)
    assert "MOCHA 2025-08-19" in (d/"wrapped/caller.log").read_text()
    warnings=(d/"wrapped/WARNINGS.md").read_text()
    assert "adjust-BAF-LRR" in warnings and "regress-BAF-LRR" in warnings
    with (d/"calls.tsv").open() as f:
        records=list(csv.DictReader(f,delimiter="\t"))
    assert len(records)==3
    assert {r["sample_id"]:r["type"] for r in records}=={"neutral":"CN-LOH","loss":"Loss","gain":"Gain"}
    for name in ["calls.tsv","stats.tsv"]:
        assert sha(d/name)==sha(d/"wrapped"/name)
    def decoded(name):
        return run([a.bcftools,"view","--no-version","-H",name],d)
    raw=decoded("direct.bcf")
    assert raw==decoded("wrapped/annotated.bcf") and len(raw.splitlines())==7200
    run([a.bcftools,"view","--no-version","-Ob","-o","noindex.bcf","array.vcf"],d)
    cli(a,"unindexed",d,["call","--genome","GRCh38","--input",d/"noindex.bcf","--bcftools",a.bcftools],3)
    run([a.bcftools,"annotate","-x","FORMAT/BAF","-Ob","-o","nobaf.bcf","array.bcf"],d)
    run([a.bcftools,"index","nobaf.bcf"],d)
    cli(a,"invalid",d,["call","--genome","GRCh38","--input",d/"nobaf.bcf","--bcftools",a.bcftools],2)
    return dict(samples=4, records=7200, alerts=["adjust-BAF-LRR","regress-BAF-LRR"],
                events=[r["type"] for r in records], exit_checks=[0,3,2],
                calls=sha(d/"calls.tsv"),stats=sha(d/"stats.tsv"),records_sha256=hashlib.sha256(raw).hexdigest(),
                bcftools_sha256=sha(a.bcftools),version="2025-08-19")

R_ORACLE=r"""
library(dplyr)
library(data.table)
args <- commandArgs(TRUE)
src <- readLines(file.path(args[1],"PARPiCarbo_CH.Rmd"), warn=FALSE,encoding="UTF-8")
part <- function(i,j) paste(src[i:j],collapse="\n")
mocha_df <- fread(file.path(args[1],"mocha_df.minimum.csv"))
mocha_timepoints <- fread(file.path(args[1],"mocha_timepoints.minimum.csv"))
eval(parse(text=src[152]))
copy <- eval(parse(text=paste0(part(2434,2452)," %>% ",part(2454,2454)," identity()")))
eval(parse(text=part(2526,2529)))
eval(parse(text=part(2587,2592)))
detect <- eval(parse(text=paste0(part(2594,2599)," identity()")))
fit <- function(f,ref) {
  co <- coef(summary(f))[-1,,drop=FALSE]
  data.frame(baseline=ref, comparison=sub("^Cohort","",rownames(co)), estimate=co[,1],
             std_error=co[,2], p=co[,4], df=f$df.residual)
}
full <- glm(growth_rate ~ Cohort, data=df_to_plot)
pair <- glm(growth_rate ~ Cohort, data=df_to_plot %>% filter(Cohort != "Healthy") %>%
            mutate(Cohort=factor(Cohort,levels=c("Carboplatin","PARPi"))))
est <- rbind(fit(full,"Healthy"),fit(pair,"Carboplatin"))
writeout <- function(x,name) write.table(x,paste0(name,".ref"),sep="\t",row.names=FALSE,quote=FALSE)
writeout(copy,"copy-change")
writeout(detect,"detection")
writeout(est,"contrasts")
writeout(df_to_plot %>% mutate(calculated=log(cf_post/cf_pre)/change_in_days,reported=growth_rate),"growth")
"""

def check_study(a,d):
    source=a.source.resolve()
    assert all(sha(source/name)==h for name,h in AUTHOR_FILES.items())
    (d/"oracle.R").write_text(R_ORACLE)
    run([a.rscript,"--vanilla","oracle.R",source],d)
    opts=["serial","--calls",source/"mocha_df.minimum.csv","--timepoints",source/"mocha_timepoints.minimum.csv"]
    cli(a,"serial",d,opts)
    cli(a,"missing",d,["call","--bcftools",d/"missing","--input",d/"absent","--genome","GRCh38"],3)
    def rows(path):
        with path.open(encoding="utf-8") as f:
            return list(csv.DictReader(f,delimiter="\t"))
    comparisons={}
    for name,keys,fields in [
        ("copy-change",["chr","COPY_CHANGE"],["n","prop"]),
        ("detection",["Cohort","mCA_Detected"],["total_patients","total_samples","proportion"]),
        ("contrasts",["baseline","comparison"],["df","estimate","std_error","p"]),
        ("growth",[],["reported","calculated"])
    ]:
        direct=rows(d/(name+".ref"))
        actual=rows(d/"serial"/(name+".tsv"))
        assert len(direct)==len(actual)>0
        key=lambda r:tuple(r[k] for k in keys)
        worst=0
        for x,y in zip(sorted(direct,key=key),sorted(actual,key=key)):
            assert key(x)==key(y)
            if not keys:
                assert (x["Cohort"],x["mCA_Detected"])==(y["Cohort"],y["mCA_Detected"])
            for f in fields:
                error=abs(float(x[f])-float(y[f]))
                assert error<1e-12,(name,f,error)
                worst=max(worst,error)
        comparisons[name]=dict(rows=len(actual),max_absolute_error=worst)
    rates=rows(d/"serial/growth.tsv")
    detection=rows(d/"serial/detection.tsv")
    assert len(rates)==57 and sum(int(r["total_patients"]) for r in detection)==41
    assert max(abs(float(r["difference"])) for r in rates)<5e-10
    return dict(source_sha256=AUTHOR_FILES,comparisons=comparisons,patient_category_pairs=41,
                rate_disagreement_max=max(abs(float(r["difference"])) for r in rates),exit_checks=[0,3])

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--source",type=Path)
    group.add_argument("--bcftools",type=Path)
    a=p.parse_args()
    a.jar=a.jar.resolve()
    with TemporaryDirectory(prefix="mocha-") as temp:
        d=Path(temp)
        result={"jar_sha256":sha(a.jar)}
        if a.bcftools:
            a.bcftools=a.bcftools.resolve()
            result["plugin"]=check_plugin(a,d)
        else:
            result["study"]=check_study(a,d)
    with a.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print(result)
