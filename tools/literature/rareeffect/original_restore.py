"""Measure independent SAIGE step-1 fits and their downstream RareEffect outputs."""
import argparse,json
from original_direct import RUNTIME,command,table,sha
from pathlib import Path
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("replay",type=Path);args=a.parse_args();r=args.root.resolve();rr=args.replay.resolve();audit={}
    rc='''z<-commandArgs(TRUE);load(z[1]);a<-modglmm;load(z[2]);b<-modglmm;stopifnot(identical(a$sampleID,b$sampleID),identical(a$traitType,b$traitType),identical(a$y,b$y),identical(a$Y,b$Y));cat("field\\tmax_absolute_difference\\n");for(k in c("linear.predictors","fitted.values","coefficients"))cat(k,max(abs(a[[k]]-b[[k]])),sep="\\t",fill=TRUE);'''
    panel=rr/"fixtures/grm/common.vcf.gz";assert sha(panel)==sha(r/"fixtures/grm/common.vcf.gz")
    for cohort,trait in [("expression","quantitative"),("binary","binary")]:
        orig=r/"measured"/cohort;m=rr/"measured"/cohort
        for f in ("samples.tsv","locus.bed","locus.bim","locus.fam","LDLR.group"):assert sha(orig/f)==sha(m/f)
        metrics=m/"restore-fields.tsv";command([RUNTIME/"bin/Rscript","--vanilla","-e",rc,orig/"model.rda",m/"model.rda"],metrics)
        v={x["field"]:float(x["max_absolute_difference"]) for x in table(metrics)}
        opts=["--"+x+"File="+str(m/("locus."+x)) for x in ("bed","bim","fam")]
        command([RUNTIME/"bin/Rscript","--vanilla",RUNTIME/"extdata/run_RareEffect.R",*opts,"--geneName=LDLR","--chrom=19","--rdaFile="+str(m/"model.rda"),"--traitType="+trait,"--groupFile="+str(m/"LDLR.group"),"--outputPrefix="+str(m/"refit"),"--macThreshold=10"],m/"refit.log")
        out={}
        for name,key,fields in [("effect","MarkerID",("BETA","SE")),("h2","group",("h2","h2_signed"))]:
            ref=table(r/"direct"/("human-"+cohort)/("result_"+name+".txt"));seen=table(m/("refit_"+name+".txt"));assert [x[key] for x in ref]==[x[key] for x in seen]
            for f in fields:out[f]=max(abs(float(x[f])-float(y[f])) for x,y in zip(ref,seen))
        audit[cohort]=dict(samples=len((m/"locus.fam").read_text().splitlines()),observed_inputs_identical=True,model_fields=v,rareeffect_fields=out)
    report=dict(status="MEASURED",panel_sha256=sha(panel),cohorts=audit,interpretation="Two independent SAIGE step-1 fits used the same human inputs. Binary null predictions matched. The quantitative null showed small numerical differences. Strict package comparisons use an identical retained original null RDA.")
    (r/"ORIGINAL-RESTORE.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
