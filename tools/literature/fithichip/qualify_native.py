"""Compare Java significance/merge stages with an R oracle and the MIT Python reference."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

TABLE = "242ff2379e1866eae266ffaa44befc6d3801d7425dda072f53e7f2281b4c9641"
MERGER = "3a99efa7cd7c60267be11f3789e82629517a83715c0900ee9d6a13f2bbd8acb6"
PIN = "0ea1ac21be870908c672316ffbb630189dc6fae2"
COLUMNS = ["p_Bias","dbinom_Bias","P-Value_Bias","Q-Value_Bias"]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(argv, log):
    with log.open("w") as f:
        subprocess.run(list(map(str, argv)), stdout=f, stderr=subprocess.STDOUT, check=True)


def reference(args):
    d = args.work
    assert digest(args.input) == TABLE and digest(args.merger) == MERGER
    keep = d/"published-significant.tsv"
    with gzip.open(args.input, "rt") as f, keep.open("w") as out:
        out.write(f.readline())
        for line in f:
            if float(line.split()[-1]) < .01:
                out.write(line)
    run([args.python, args.merger, "--InpFile", keep, "--OutFile", d/"direct-merged.tsv",
         "--headerInp", "1", "--binsize", "5000", "--percent", "100", "--Neigh", "2"], d/"merge-reference.log")
    source = """
args <- commandArgs(trailingOnly=TRUE)
x <- read.delim(gzfile(args[1]), check.names=FALSE)
e <- x[["exp_cc_Bias"]]
observed <- x$cc
stopifnot(nrow(x)==275041L, all(x$chr1=="chr16"), all(x$chr2=="chr16"))
for (mode in c("current","stored")) {
    n <- if (mode=="current") as.integer(sum(e)) else 62392882L
    prob <- if (mode=="current") e/n else x[["p_Bias"]]
    mass <- dbinom(observed,n,prob)
    p <- mass + pbinom(observed,n,prob,lower.tail=FALSE)
    q <- p.adjust(p,method="BH")
    comparison <- data.frame(prob,mass,p,q,check.names=FALSE)
    names(comparison) <- c("p_Bias","dbinom_Bias","P-Value_Bias","Q-Value_Bias")
    options(digits=17)
    h <- gzfile(file.path(args[2],paste0(mode,"-R.tsv.gz")),"wt")
    write.table(comparison,file=h,row.names=FALSE,col.names=TRUE,quote=FALSE,sep="\\t")
    close(h)
    cat(mode,n,sum(q<.01),R.version.string,"\\n")
}
"""
    run([args.rscript,"--vanilla","-e",source,args.input,d], d/"R-reference.log")


def scientific_comparison(input_path, java_path, r_path, compare_published):
    def stats():
        return {"max_absolute":0.0,"max_absolute_log10_positive":0.0,"zero_pattern_differences":0}
    direct = {key: stats() for key in COLUMNS}
    published = {key: stats() for key in COLUMNS}
    def observe(s,a,b):
        s["max_absolute"] = max(s["max_absolute"],abs(a-b))
        if a > 0 and b > 0:
            s["max_absolute_log10_positive"] = max(s["max_absolute_log10_positive"],abs(math.log10(a)-math.log10(b)))
        else:
            s["zero_pattern_differences"] += int((a==0)!=(b==0))
    count = significant = source_significant = changes = 0
    with gzip.open(input_path,"rt") as original, java_path.open() as model, gzip.open(r_path,"rt") as oracle:
        inputs = csv.DictReader(original, delimiter="\t")
        results = csv.DictReader(model, delimiter="\t")
        rr = csv.DictReader(oracle, delimiter="\t")
        for inp, java, ref in zip(inputs,results,rr,strict=True):
            assert all(inp[k] == java[k] for k in inputs.fieldnames[:7])
            for key in COLUMNS:
                value = float(java[key])
                observe(direct[key],value,float(ref[key]))
                observe(published[key],value,float(inp[key]))
            count += 1
            a, b = float(java[COLUMNS[-1]])<.01, float(inp[COLUMNS[-1]])<.01
            significant += a
            source_significant += b
            changes += (a!=b)
    assert count == 275041 and source_significant == 1930
    for s in direct.values():
        assert s["max_absolute"] < 5e-12 and s["zero_pattern_differences"]==0, direct
    if compare_published:
        for key in COLUMNS[:3]:
            assert published[key]["max_absolute"] < 5e-10, published
    return dict(rows=count,reference=direct,comparison_to_released_genome_fitted_table=published,
                native_chr16_Q_lt_001=significant,published_Q_lt_001=source_significant,changed_decisions=changes)


def compare_merge(java, reference):
    with java.open() as j, reference.open() as r:
        x = csv.reader(j,delimiter="\t");y=csv.reader(r,delimiter="\t")
        assert next(x) == next(y)
        count = 0
        for a,b in zip(x,y,strict=True):
            assert len(a)==len(b)==15
            for i in range(15):
                if i in (0,3):
                    assert a[i]==b[i]
                else:
                    assert float(a[i])==float(b[i]),(i,a,b)
            count += 1
        return count


def packaged(args):
    d = args.work
    assert digest(args.input)==TABLE and digest(args.merger)==MERGER
    reference_dir = args.reference_dir or d
    prefix=[args.java, "-Xmx2g", "-jar", args.jar, "fit-hichip"]
    results = {}
    for mode, flags in [("current",[]),("stored",["--stored-probability","true","--trials","62392882"])]:
        target=d/(mode+"-java")
        run([*prefix,"score-expected","--interactions",args.input,"--out",target,*flags], d/(mode+"-java.log"))
        results[mode]=scientific_comparison(args.input,target/"scored.tsv",reference_dir/(mode+"-R.tsv.gz"),mode=="stored")
    run([*prefix,"merge","--interactions",args.input,"--resolution","5000","--fdr","0.01",
         "--out",d/"java-merged"], d/"java-merged.log")
    count=compare_merge(d/"java-merged/loops.tsv",reference_dir/"direct-merged.tsv")
    assert count>0
    evidence={"status":"PASS","package_sha256":digest(args.jar),"author_source":PIN,"reference_sha256":TABLE,
              "reference":"Upstream TestData/DiffLoopData, Category1 Replicate1 chr16. This chromosome slice was published in April 2019.",
              "python_merger_sha256":MERGER,"driver_sha256":digest(Path(__file__)),
              "R_reference":(reference_dir/"R-reference.log").read_text().splitlines(), "scores":results,
              "merged":{"original_significant_rows":1930,"retained":count,"identical_ordered_columns":15,
                        "published_threshold":.01,"resolution_bp":5000,
                        "original_sha256":digest(reference_dir/"direct-merged.tsv"),"native_sha256":digest(d/"java-merged/loops.tsv")},
              "scope":"Current mode refits the trial total from supplied chr16 expectations. Stored mode uses released probabilities and the independently identified 62,392,882 integer binomial trials. Both BH adjustments are chr16-local. Default merging uses the original published Q values."}
    (d/"NATIVE-COMPARISON.json").write_text(json.dumps(evidence,indent=2)+"\n")
    print("Matched",count,"merged rows and",2*results["current"]["rows"],"scored rows.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["reference","packaged"])
    for field in ("input","merger","work"):
        parser.add_argument("--"+field,type=Path,required=True)
    parser.add_argument("--python",default="python3")
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--reference-dir",type=Path,help="Existing direct Python and R results when qualifying a separate JAR directory")
    parser.add_argument("--java",default="java")
    parser.add_argument("--jar",type=Path)
    args=parser.parse_args()
    if args.mode=="reference":
        reference(args)
    else:
        packaged(args)
