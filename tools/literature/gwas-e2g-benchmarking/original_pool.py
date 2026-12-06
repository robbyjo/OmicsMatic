#!/usr/bin/env python3
"""Compare original pooling helpers with Java using all original study result rows."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from original_compare import comparison, read, sha

CASES = {"curve":"chromosome22/results/scE2G_multiome/variant_overlap/enrichmentRecallAcrossThresholds.forBiosamplePBMC_17_B.tsv.gz",
         "overlap": "chromosome22/results/scE2G_multiome/variant_overlap/enrichmentRecall.thresholded.traitByBiosample.tsv.gz",
         "link": "genome-linking/results/scE2G_multiome/gene_linking/precisionRecall.traitByBiosample.tsv.gz",
         "baseline": "genome-linking/results/baseline/gene_linking/precisionRecall.byTrait.tsv.gz"}


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    r_out=args.out/"original"
    r_run=subprocess.run(["Rscript","--vanilla",str(Path(__file__).with_name("original_pool.R")),
                          str(args.upstream),str(args.runs),str(r_out)],capture_output=True,text=True)
    (args.out/"original.log").write_text(r_run.stdout+r_run.stderr)
    if r_run.returncode:
        raise RuntimeError(f"Original grouping helpers exited {r_run.returncode}. Inspect original.log")
    cases=[]
    for mode, relpath in CASES.items():
        data=args.runs/relpath
        dest=args.out/mode
        cli=subprocess.run(["java","-jar",str(args.jar),"gwas-e2g-benchmark","pool","--type",mode,
                            "--input",str(data),"--out",str(dest)],capture_output=True,text=True)
        (args.out/(mode+".log")).write_text(cli.stdout+cli.stderr)
        record={"type":mode,"input_rows":len(read(data)),"input_sha256":sha(data),"original_exit":0,
                "java_exit":cli.returncode}
        if cli.returncode:
            record.update(passed=False,error=cli.stderr[-800:])
        else:
            original=r_out/(mode+".tsv")
            native=dest/"results.tsv"
            x, y=read(original), read(native)
            if not x or not y or set(x[0])!=set(y[0]):
                raise ValueError("Pooled scientific output fields differ: "+mode)
            ordered=[{k:r[k] for k in x[0]} for r in y]
            record.update(comparison(x,ordered,["method","intersectPoPS"] if mode=="link" else ["method","threshold"] if mode=="curve" else ["method"],original,native))
            record["original_column_order_same_as_packaged"]=list(x[0])==list(y[0])
            record["pooled_original_rows"]=x
            record.pop("source_Lym_examples",None)
        cases.append(record)
    good=all(c["passed"] for c in cases)
    receipt={"status":"PASS" if good else "FAIL","workflow_commit":"c43bee694c6abfa1cf54477fc433ba8e370ded18",
             "jar_sha256":sha(args.jar),"cases":cases,
             "scope":"The original grouped helpers pool every supplied trait/biosample observation, including individual and ALL group observations. This comparison evaluates pooling behavior across these explicitly selected public inputs."}
    with (args.out/"ORIGINAL-POOLING.json").open("x") as f:json.dump(receipt,f,indent=2);f.write("\n")
    return 0 if good else 2


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("jar","runs","upstream","out"):
        p.add_argument("--"+arg,required=True,type=lambda s:Path(s).absolute())
    sys.exit(main(p.parse_args()))
