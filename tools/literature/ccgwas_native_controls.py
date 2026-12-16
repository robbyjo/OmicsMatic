"""Compare the packaged two-disorder calculation with the directly installed authors' R package."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import norm

COMMIT = "ce9764da946189623a0164f156ad119773bc32f5"
MODEL = dict(A_name="SCZ", B_name="BIP", K_A1A0=.004, K_A1A0_low=.004, K_A1A0_high=.01,
             K_B1B0=.01, K_B1B0_low=.005, K_B1B0_high=.02, h2l_A1A0=.2, h2l_B1B0=.2,
             rg_A1A0_B1B0=.7, intercept_A1A0_B1B0=.2425, m=10000, N_A1=40675,
             N_B1=20352, N_A0=64643, N_B0=31358, N_overlap_A0B0=24265)
DRIVER = """
a <- commandArgs(TRUE)
.libPaths(c(a[1], .libPaths()))
suppressPackageStartupMessages({library(data.table); library(R.utils); library(CCGWAS)})
stopifnot(packageDescription("CCGWAS")$RemoteSha == "ce9764da946189623a0164f156ad119773bc32f5")
opt <- read.delim(a[4],colClasses="character",na.strings=NULL)
v <- setNames(as.list(opt$value), opt$parameter)
for(k in setdiff(names(v), c("A_name","B_name"))) v[[k]] <- as.numeric(v[[k]])
do.call(CCGWAS::CCGWAS, c(v,list(outcome_file=a[5],sumstats_fileA1A0=a[2],sumstats_fileB1B0=a[3],save.all=TRUE)))
"""

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def table(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def make_inputs(folder, with_se, low_effective_n=False):
    # Invert the published balanced-frequency odds transformation to obtain calibrated test effects.
    def row(i, position, effect_z, n, frequency, allele, swap=False, chrno=1):
        if low_effective_n:
            n *= .3
        slope = effect_z / np.sqrt(n) / (2*np.sqrt(2*frequency*(1-frequency)))
        c = frequency*(1-frequency)*slope*slope + .25
        odds = (c+.5*slope)/(c-.5*slope)
        if swap:
            odds,frequency,allele = 1/odds,1-frequency,allele[::-1]
        return dict(SNP=i, CHR=chrno, BP=position, EA=allele[0],NEA=allele[1],FRQ=frequency,
                    OR=odds,SE=(abs(math.log(odds)/effect_z) if effect_z else .01),
                    P=2*norm.sf(abs(effect_z)),Neff=n)
    cases = [
        ("lead",2,9,-6), ("common",1000001,40,40), ("outside",2000001,9,-6),
        ("weak",3000001,.1,-.7), ("same",4000001,3.7,3.7), ("reverse",5000001,-8,7),
        ("tieA",6000001,9,3), ("tieB",6000011,9,-3), ("amb",7000001,2,3),
        ("badpos",8000001,4,-1), ("dupe",9000000,5,-4), ("dupe",9000001,5,-4)]
    a,b=[],[]
    for j,(i,pos,za,zb) in enumerate(cases):
        ab=("AT" if i=="amb" else "AC")
        a.append(row(i,pos,za,100000,.37,ab))
        b.append(row(i,pos+int(i=="badpos"),zb,90000,.37,ab,swap=j%2==0))
    a.append(row("lead",2,9,20000,.37,"AC"))
    for chrom, pair in [(3, [(11,3),(12,12)]),(4, [(11,-10),(16,16)])]:
        for j, (za,zb) in enumerate(pair):
            name = f"screen{chrom}_{j}"
            a.append(row(name,100+j,za,100000,.37,"AC",chrno=chrom))
            b.append(row(name,100+j,zb,90000,.37,"AC",chrno=chrom))
    for i in range(300):
        za,zb=np.sin(i+.4)*3,np.cos(i+.7)*2
        a.append(row("rs"+str(i),100+511*i,za,90000+(i%20)*500,.1+(i%11)/20,"AC",chrno=2))
        b.append(row("rs"+str(i),100+511*i,zb,80000+(i%20)*500,.1+(i%11)/20,"AC",swap=i%3==0,chrno=2))
    if not with_se:
        for sample in (a,b):
            for r in sample:
                del r["SE"]
    for filename, rows in (("a.tsv",a),("b.tsv",b)):
        write(folder/filename,rows)
    return folder/"a.tsv",folder/"b.tsv"

def compare(folder, p):
    original = table(folder/"direct.results.ALL.gz")
    native = table(folder/"native/results.tsv")
    assert [r["SNP"] for r in original] == [r["SNP"] for r in native]
    fields, errors = 0, []
    literal={"SNP","CHR","BP","EA","NEA","CCGWAS_signif","potential_tagging_stresstest"}
    for r,s in zip(original,native):
        for k in r:
            if k in literal:
                assert r[k]==s[k],(r["SNP"],k,r[k],s[k])
            else:
                x,y=float(r[k]),float(s[k])
                assert math.isclose(x,y,rel_tol=.005,abs_tol=5e-320),(r["SNP"],k,x,y)
                if x: errors.append(abs(y/x-1))
                fields+=1
    raw=[(float(r["A1A0_beta"]),float(r["B1B0_beta"]),float(r["A1A0_se"]),float(r["B1B0_se"])) for r in native]
    raw=np.array(raw); err=np.mean(raw[:,2:]**2,axis=0)
    k=np.array([p["K_A1A0"],p["K_B1B0"]]); h=np.array([p["h2l_A1A0"],p["h2l_B1B0"]])
    variances=h*(norm.pdf(norm.ppf(k))/(2*k*(1-k)))**2/p["m"]
    cov=p["rg_A1A0_B1B0"]*np.sqrt(variances.prod())
    g=np.array([[variances[0],cov],[cov,variances[1]]])
    theory=p["N_overlap_A0B0"]/(p["N_A0"]*p["N_B0"]*np.sqrt((1/p["N_A1"]+1/p["N_A0"])*(1/p["N_B1"]+1/p["N_B0"])))
    rho=round(min(p["intercept_A1A0_B1B0"],theory),4) if p["intercept_A1A0_B1B0"]!="NA" else 0
    omega=np.array([[err[0],rho*np.sqrt(err.prod())],[rho*np.sqrt(err.prod()),err[1]]])
    exact=np.array([1-k[0],k[1]-1])
    ols=np.linalg.solve(g+omega,g@exact)
    weights=table(folder/"native/weights.tsv")
    fitted=np.array([float(weights[0]["A1A0"]),float(weights[0]["B1B0"])])
    assert np.allclose(ols,fitted,atol=3e-15,rtol=3e-14)
    worst=0
    for w,kind in ((ols,"OLS"),(exact,"Exact")):
        expected_beta=raw[:,:2]@w
        term=raw[:,2:]*w
        se=np.sqrt((term**2).sum(axis=1)+2*rho*term.prod(axis=1))
        for vals,field in ((expected_beta,"beta"),(se,"se"),(2*norm.sf(abs(expected_beta/se)),"pval")):
            actual=np.array([float(row[kind+"_"+field]) for row in native])
            delta=np.max(abs(actual-vals));worst=max(worst,delta)
            assert np.allclose(actual,vals,rtol=4e-13,atol=2e-15)
    direct_fst={r[""]:float(r["Fst"]) for r in table(folder/"direct.Fst.txt")}
    native_model={r["component"]:float(r["value"]) for r in table(folder/"native/model.tsv") if r["value"]!="NA"}
    for key in [k for k in direct_fst if k.startswith("Fst_")]:
        assert math.isclose(direct_fst[key],native_model[key],rel_tol=1e-13)
    return dict(retained=len(native),original_printed_numbers=fields,original_printed_max_relative_error=max(errors),
                matched_exact_status_and_identifiers=True,marked_significant=sum(r["CCGWAS_signif"]=="1" for r in native),
                tagged=sum(r["potential_tagging_stresstest"]=="1" for r in native),
                independent_high_precision_fields=len(native)*6+2,independent_max_abs_error=float(worst),
                matched_original_fst=6,error_correlation=rho)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for arg in ("work","original-fixtures","jar","r-library","receipt"):
        ap.add_argument("--"+arg,required=True,type=Path)
    ap.add_argument("--java",default="java")
    ap.add_argument("--rscript",default="Rscript")
    o=ap.parse_args()
    work=o.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    driver=work/"direct.R"; driver.write_text(DRIVER,encoding="utf-8")
    fixture=o.original_fixtures.resolve()
    sourceA=fixture/"test.casecontrol.gwas.SCZ.10snps.txt.gz"
    sourceB=fixture/"test.casecontrol.gwas.BIP.10snps.txt.gz"
    result={}
    for name in ["authors","generated-standard-errors","generated-p-values","generated-negative-intercept","generated-low-effective-N"]:
        d=work/name
        d.mkdir()
        p=MODEL.copy()
        if name=="authors":
            a,b=sourceA,sourceB
        else:
            a,b=make_inputs(d,name!="generated-p-values",name=="generated-low-effective-N")
            if name=="generated-p-values":
                p["intercept_A1A0_B1B0"]="NA"
            if name=="generated-negative-intercept":
                p.update(intercept_A1A0_B1B0=-.10253,N_overlap_A0B0=0)
        params=d/"parameters.tsv"
        write(params,[dict(parameter=k,value=v) for k,v in p.items()])
        cmds=[
            [o.rscript,"--vanilla",str(driver),str(o.r_library.resolve()),str(a),str(b),str(params),str(d/"direct")],
            [o.java,"-jar",str(o.jar.resolve()),"ccgwas","analyze","--a",str(a),"--b",str(b),"--parameters",str(params),
             "--out",str(d/"native"),"--no-config","--no-log"]]
        for i,argv in enumerate(cmds):
            with (d/("log-"+str(i))).open("w") as log:
                subprocess.run(argv,check=True,stdout=log,stderr=subprocess.STDOUT)
        result[name]=compare(d,p)
    receipt=dict(case_count=len(result),jar_sha256=sha(o.jar),verifier_sha256=sha(Path(__file__)),
                 original_commit=COMMIT,original_version="0.1.0",cases=result,
                 input_sha256={s.name:sha(s) for s in [sourceA,sourceB]},cohort="two authors' example summaries plus constructed numerical controls",
                 independent="NumPy covariance solve and SciPy Gaussian tails conditional on each harmonized row",
                 original_precision="release .results.ALL.gz prints formatted columns with three requested significant digits")
    o.receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")

if __name__=="__main__":
    main()
