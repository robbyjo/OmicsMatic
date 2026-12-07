"""Compare matched real human LDLR analyses launched through the public CLI with direct original analysis."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(p):
    with p.open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def compare(a,b,rtol=2e-12,atol=2e-12):
    ref,got=read(a),read(b)
    if ref[0]!=got[0] or len(ref)!=len(got):
        raise ValueError(("Dimension/header mismatch",a,b))
    count=special=labels=0
    maxerr=0
    for x,y in zip(ref[1:],got[1:]):
        for col,left,right in zip(ref[0],x,y):
            if col in ("id","type","test"):
                assert left==right,(a,b,col,left,right)
                labels+=1
                continue
            if left in ("NA","NaN") or right in ("NA","NaN"):
                assert left==right,(a,b,left,right)
                special+=1
                continue
            v,w=float(left),float(right)
            assert math.isclose(v,w,rel_tol=rtol,abs_tol=atol),(a,b,col,v,w)
            count+=1
            maxerr=max(maxerr,abs(v-w))
    return dict(rows=len(ref)-1,finite_numeric_fields=count,matching_nonfinite=special,exact_labels=labels,
                max_absolute_difference=maxerr,identical_bytes=digest(a)==digest(b))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","data","reference-root","r-base","work","out"):
        ap.add_argument("--"+k,required=True,type=Path)
    ap.add_argument("--jar-sha",required=True)
    ap.add_argument("--java",default="java")
    ap.add_argument("--rscript",default="/usr/bin/Rscript")
    o=ap.parse_args()
    assert digest(o.jar)==o.jar_sha
    o.work.mkdir(parents=True,exist_ok=False)
    human=json.loads((o.data/"summary.json").read_bytes())
    results={}
    def launch(name,operation,opts):
        dest=o.work/name
        cmd=[o.java,"-jar",str(o.jar),"allelic-series",operation,"--out",str(dest)]
        for k,v in opts.items():cmd+=["--"+k,str(v)]
        proc=subprocess.run(cmd,capture_output=True,text=True,timeout=900)
        assert proc.returncode==0,(name,proc.stderr)
        return dest
    # Preserve the genotype sample axis / order while permuting keyed supplemental inputs.
    shuffled={}
    for key,file in (("covariates","covariates.tsv"),("phenotypes","phenotypes.tsv")):
        lines=(o.data/file).read_text().splitlines()
        path=o.work/("reversed-"+file)
        path.write_text("\n".join([lines[0],*reversed(lines[1:])])+"\n")
        shuffled[key]=path
    for v in ("0.1.1.2","0.1.1.5"):
        opts={"release":v,"rscript":o.rscript,"r-library":o.r_base/v/"library","seed":204}
        data={"annotations":o.data/"annotations.tsv","genotypes":o.data/"genotypes.tsv",**shuffled}
        direct=o.reference_root/("direct-"+v)
        g=launch(v+"-genotype","original-genotype",{**opts,**data})
        ss=launch(v+"-sumstats","original-sumstats",{**opts,**data})
        s=launch(v+"-summary","original-summary",{**opts,"input":ss/"sumstats.tsv","ld":ss/"ld.tsv"})
        native=launch(v+"-native","summary",{"input":ss/"sumstats.tsv","ld":ss/"ld.tsv"})
        vals={}
        for path,pairs in [(g,[("pvalues.tsv","genotype-pvalues.tsv"),("betas.tsv","genotype-betas.tsv"),("counts.tsv","genotype-counts.tsv")]),
                           (ss,[("sumstats.tsv","sumstats.tsv"),("ld.tsv","ld.tsv")]),
                           (s,[("pvalues.tsv","summary-pvalues.tsv"),("betas.tsv","summary-betas.tsv")])]:
            for output,ref in pairs:
                vals[ref]=compare(direct/ref,path/output)
        # The source checks absence of a category and still reports the partial class design and full omnibus.
        for run in (g,s):
            assert "no variants" in (run/"WARNINGS.md").read_text().lower()
        native_vals={k:compare(direct/("summary-"+k),native/k,1e-5,1e-8) for k in ("pvalues.tsv","betas.tsv")}
        results[v]=dict(original_tables=vals,native_summary=native_vals,
                        genotype_pvalues={r[0]:float(r[2]) for r in read(g/"pvalues.tsv")[1:]},
                        summary_pvalues={r[0]:float(r[2]) for r in read(s/"pvalues.tsv")[1:]},
                        original_object_hashes={k:digest(path) for k,path in (("geno",g/"original/fit.rds"),("stats",ss/"original/sumstats.rds"),("ss",s/"original/fit.rds"))})
    report=dict(status="PASS",jar_sha256=o.jar_sha,expression_id=human["expression_target"],participants=human["participants"],
                populations=human["population_counts"],observed_rare_snps_annotated=human["observed_rare_snps_submitted_for_vep"],
                variant_categories=human["variant_counts_by_category"],covariates=human["predictor_columns"],fits=results,
                interpretation="A molecular phenotype measured in an independent public cohort. The Figure 5 lipid-trait cohorts are separate.")
    o.out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
