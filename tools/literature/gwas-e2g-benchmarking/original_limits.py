#!/usr/bin/env python3
"""Compare upstream errors and valid empty results with the packaged statistical commands."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from original_compare import METHOD, SAMPLE, sha, write


def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    orig=a.out/"direct"
    rr=subprocess.run(["Rscript","--vanilla",str(Path(__file__).with_name("original_limits.R")),
                       str(a.upstream),str(a.runs),str(orig)],capture_output=True,text=True)
    (a.out/"original.log").write_text(rr.stdout+rr.stderr)
    if rr.returncode: raise RuntimeError("Check original.log, source limit harness failed")
    with (orig/"original-limits.tsv").open() as f:
        original={r["mode"]:r for r in csv.DictReader(f,delimiter="\t")}
    c=a.runs/"chromosome22"
    p=c/"tmp/GWAS_E2G_benchmarking/results"/METHOD/"biosamples"/SAMPLE
    sample=a.out/"sample-empty.tsv"
    write(sample,[["biosample","overlaps","bpEnhancers","nCommonVariantsOverlappingEnhancers","biosampleGroup"],
                  [SAMPLE,orig/"empty.tsv",975175,2883,"false"]])
    curve=a.out/"curve-empty.tsv"
    fields=["biosample","overlaps","backgroundOverlaps"]
    background=p/"enhancerPredictions.bgVariantIntersection.tsv.gz"
    write(curve,[fields,[SAMPLE,orig/"empty.tsv",background]])
    populated=a.out/"curve-populated.tsv"
    write(populated,[fields,[SAMPLE,p/"enhancerPredictions.variantIntersection.tsv.gz",background]])
    common=["--variants",c/"results/variants/filteredGWASVariants.merged.sorted.tsv.gz",
            "--background-count",(c/"results/variants/bgVariants.distalNoncoding.count.txt").read_text().strip(),
            "--method",METHOD,"--trait-groups","ALL"]
    checks={"link":("link",["--genes",a.upstream/"resources/UKBiobank.ABCGene.anyabc.tsv","--intersections",orig/"unrecognized.tsv","--biosample",SAMPLE,"--method",METHOD]),
            "overlap":("overlap",[*common,"--samples",sample]),
            "curve":("curve",[*common,"--samples",curve,"--biosample",SAMPLE,"--thresholds",c/"results"/METHOD/"thresholdSpan.tsv"]),
            "curve_above_all":("curve",[*common,"--samples",populated,"--biosample",SAMPLE,"--thresholds",orig/"above-all.tsv"])}
    records=[]
    for case,(mode,opts) in checks.items():
        dest=a.out/(case+"-native")
        run=subprocess.run(["java","-jar",str(a.jar),"gwas-e2g-benchmark",mode,*map(str,opts),"--out",str(dest)],capture_output=True,text=True)
        (a.out/(case+".log")).write_text(run.stdout+run.stderr)
        result=dest/"results.tsv"
        exists=result.is_file()
        if exists:
            with result.open() as stream: n=sum(1 for _ in stream)-1
        else:n=None
        original_ok=original[case]["outcome"]=="PASS"
        match=(run.returncode==0 and n==0) if original_ok else (run.returncode==2 and not exists)
        records.append({"case":case,"original":original[case],"native_exit":run.returncode,"native_result_rows":n,
                        "native_output_exists":exists,"native_message":run.stderr.strip().replace(str(a.out),"<WORK>")[:550],"passed":match})
    status=all(r["passed"] for r in records)
    with (a.out/"ORIGINAL-LIMITS.json").open("x") as f:json.dump({"status":"PASS" if status else "FAIL","jar_sha256":sha(a.jar),"cases":records},f,indent=2);f.write("\n")
    return 0 if status else 2


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","upstream","runs","out"):p.add_argument("--"+k,type=lambda s:Path(s).absolute(),required=True)
    sys.exit(main(p.parse_args()))
