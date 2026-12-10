"""Compare the packaged MAJIQTL commands with original summaries and independent R calculations."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def numeric(left, right):
    if left=="NA" or right=="NA":
        return left==right
    return math.isclose(float(left),float(right),rel_tol=3e-13,abs_tol=1e-300)


def indexed(rows, keys):
    result={tuple(row[k] for k in keys): row for row in rows}
    require(len(result)==len(rows),"Duplicate reference or observed key")
    return result


def label(v):
    return "lambda_"+format(Decimal(v).normalize(),"f")


def qualify(a):
    a.out.mkdir()
    require(sha(a.genes)=="abd0ea0b06d50d9ddaa92a4973e743c03b96e24d35bf23df6343c552fb1902a0",
            "Deposited chromosome 22 summary changed")
    def call(tag, args, code=0):
        with (a.out/(tag+".log")).open("xb") as log:
            run=subprocess.run([str(x) for x in args],stdout=log,stderr=subprocess.STDOUT)
        require(run.returncode==code,tag+" failed. Inspect the recorded diagnostic.")
    def cli(tag, operation, *args, code=0):
        dest=a.out/tag
        call(tag,["java","-jar",a.jar,"majiqtl",operation,*args,"--out",dest],code)
        return dest
    direct=a.out/"direct"
    call("oracle",[a.rscript,"--vanilla",a.oracle,a.count,a.handoff/"direct-p.tsv",direct])
    failed=cli("duplicate","sgene-fdr","--input",a.genes,code=2)
    require("--duplicate-genes rows" in (failed/"WARNINGS.md").read_text() and
            not (failed/"adjusted.tsv").exists(),"Missing duplicate-gene failure")
    ref=indexed(table(a.r_adjusted),("input_row","column"))
    expected=table(a.r_summary)
    available={float(r["alpha"]) for r in expected if r["policy"]=="all_rows"}
    require(0.05 in available,"Missing study threshold")
    summaries={}
    for alpha in sorted(available):
        directory=cli("chr22-"+str(alpha),"sgene-fdr","--input",a.genes,"--duplicate-genes","rows","--fdr",str(alpha))
        observed=table(directory/"summary.tsv")
        counts={r["column"]:r for r in expected if r["policy"]=="all_rows" and float(r["alpha"])==alpha}
        require(len(counts)==len(observed)==16,"Wrong number of original columns")
        for r in observed:
            require(all(int(r[k])==int(counts[r["column"]][k]) for k in
                        ["tested_rows","significant_rows","distinct_significant_genes"]), "Across-gene discovery count differs")
        best=max(int(r["distinct_significant_genes"]) for r in observed if r["column"]!="unweighted")
        for r in observed:
            require((r["co_optimal"]=="true")==(r["column"]!="unweighted" and int(r["distinct_significant_genes"])==best),
                    "Co-optimal weight differs")
        summaries[str(alpha)]={r["column"]:[int(r["significant_rows"]),int(r["distinct_significant_genes"])]
                               for r in observed}
        if alpha==0.05:
            results=indexed(table(directory/"adjusted.tsv"),("input_row","column"))
            require(results.keys()==ref.keys() and len(ref)==385*16,"Source gene or weighting column lost")
            for k,v in ref.items():
                row=results[k]
                require(all(v[c]==row[c] for c in ("gene","chrom","start","end","strand","lead_junction","lead_variant"))
                        and all(numeric(v[c],row[c]) for c in ("lead_p","raw_p","bh_q")) and
                        v["significant"].lower()==row["significant"],"Mismatch in original summary at "+str(k))
    require(summaries["0.05"]["lambda_7.5"]==[228,211] and summaries["0.05"]["unweighted"]==[197,179],
            "Released chromosome 22 result changed")
    native=cli("six-genes","weighted-test","--tests",a.handoff/"tests.tsv","--null",a.handoff/"draws.tsv")
    joined=cli("six-fdr","sgene-fdr","--format","weighted-test","--input",native/"genes.tsv")
    ref_native={(r["gene"],label(r["lambda"])):r for r in table(direct/"weighted-fdr-reference.tsv")}
    obs_native=indexed(table(joined/"adjusted.tsv"),("gene","column"))
    require(len(ref_native)==90 and obs_native.keys()==ref_native.keys(),"Connected native tests lost a gene or lambda")
    for k,r in ref_native.items():
        require(numeric(r["sgene_p"],obs_native[k]["raw_p"]) and numeric(r["bh_q"],obs_native[k]["bh_q"]),
                "End-to-end weighted test disagrees with original statistics and R FDR: "+str(k))
    reference=table(direct/"threshold-reference.tsv")
    threshold_counts={}
    for threshold in (0,0.1,0.5):
        loc=cli("count-"+str(threshold),"effect-threshold","--input",a.count,"--format","count","--threshold",str(threshold))
        output=table(loc/"effects.tsv")
        columns=("zero_null_wald_p","love2014_p","ajhg_printed_expression")
        expected=[r for r in reference if float(r["threshold"])==threshold]
        require(len(expected)==len(output)>0 and "always at least 1" in (loc/"WARNINGS.md").read_text(),"Count output")
        for actual,r in zip(output,expected):
            require(all(actual[c]==r[c] for c in ("input_row","junction","variant")) and
                    all(numeric(actual[c],r[c]) for c in columns),"Threshold test differs at row "+r["input_row"])
        threshold_counts[str(threshold)]=dict(Counter(r["result_status"] for r in output))
    report=dict(status="PASS",jar_sha256=sha(a.jar),chromosome22_source_sha256=sha(a.genes),
                author_rows=385,distinct_gene_ids=353,adjusted_statistics_compared=len(ref),
                duplicated_gene_default_exit=2,source_fdr_summary=summaries,native_to_fdr_statistics=len(ref_native),
                complete_input_handoff_sha256={n:sha(a.handoff/n) for n in ("tests.tsv","draws.tsv","direct-p.tsv")},
                blueprint_conditional_fdr_sha256=sha(joined/"adjusted.tsv"),
                original_count_shard_sha256=sha(a.count),original_count_thresholds=threshold_counts,
                literal_formula_usable_as_significance=False,verified_rule="Love et al. 2014 greaterAbs capped two-sided Wald",
                independent_inputs_sha256={k:sha(path) for k,path in [("R-adjusted",a.r_adjusted),
                ("R-summary",a.r_summary),("R-oracle",a.oracle),("python-driver",Path(__file__))]})
    (a.out/"DOWNSTREAM-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report["adjusted_statistics_compared"],report["native_to_fdr_statistics"],threshold_counts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","genes","r-adjusted","r-summary","oracle","handoff","count","out"):
        p.add_argument("--"+n,type=lambda v:Path(v).resolve(),required=True)
    p.add_argument("--rscript",default="Rscript")
    qualify(p.parse_args())
