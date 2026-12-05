"""Compare output from normal packaged CELLEX commands with independently calculated original tables.

The diagnose command records old raw-native comparisons at both precisions with normalization on/off.
The qualify command executes the shipped auto, hybrid and original engines on the original mouse control.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
from controls import KEYS, delta


def file_sha(path):
    h=hashlib.sha256()
    with path.open("rb") as content:
        for block in iter(lambda:content.read(4*1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def tables(direct, packaged):
    values={}
    for k in KEYS:
        def read(p):
            return pd.read_csv(p/(k+".tsv.gz"),sep="\t",index_col=0,float_precision="round_trip")
        left, right = read(direct),read(packaged)
        result = delta(left,right)
        diff = ~np.isclose(left.values,right.values,rtol=1e-10,atol=1e-12,equal_nan=True)
        result["outside_rtol1e_10_atol1e_12"] = int(diff.sum())
        values[k] = result
    return values


def diagnose(work, target):
    results = {}
    for dtype in ("float32","float64"):
        for mode,reference,folder in (("normalized","reference","native-candidate-"),
                                      ("no_normalization","reference-nonorm","raw-nonorm-")):
            results[dtype+"-"+mode] = tables(work/reference/dtype,work/(folder+dtype))
    report={"status":"discrepancies retained","scope":"Development raw-native candidate on the tagged mouse control",
            "candidate_jar_sha256":"5d6d31015d683afa3b28ae0c188dc67d986b4e0ce75ba0e3bbf7a0868fe1d4b8",
            "program":"cellex specificity --engine native --dtype {float32,float64} --normalize {true,false}",
            "comparisons":results}
    with target.open("x") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    for mode,stats in results.items():
        print(mode,stats["esmu"],flush=True)


def qualify(jar, reference, work):
    work.mkdir(mode=0o700)
    results, saved = {}, {}
    for dtype in ("float32","float64"):
        for engine in ("auto","hybrid","original"):
            out=work/(engine+"-"+dtype)
            args=["java","-Xmx2g","-XX:ActiveProcessorCount=2","-jar",jar,"cellex","specificity","--dtype",dtype,
                  "--counts",reference/"counts.mtx.gz","--genes",reference/"genes.tsv","--cells",reference/"cells.tsv",
                  "--out",out,"--python",sys.executable]
            if engine!="auto":
                args.extend(["--engine",engine])
            with (work/(out.name+".log")).open("x") as log:
                subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
            manifest = (out/"manifest.yaml").read_text().splitlines()
            route = "hybrid" if engine == "auto" else engine
            if "analysis_status: completed" not in manifest or "engine_used: " + route not in manifest:
                raise ValueError("Unexpected packaged route or status in " + out.name)
            observed=tables(reference/dtype,out)
            if any(v["different_finite"] for v in observed.values()):
                raise ValueError("Numeric estimates differ in "+out.name)
            results[out.name]=observed
        prepared, scored = work/("prepared-"+dtype), work/("scored-"+dtype)
        java = ["java","-Xmx2g","-XX:ActiveProcessorCount=2","-jar",jar,"cellex"]
        subprocess.run([*java,"prepare","--counts",reference/"counts.mtx.gz","--genes",reference/"genes.tsv",
                        "--cells",reference/"cells.tsv","--python",sys.executable,"--dtype",dtype,"--out",prepared],
                       check=True,capture_output=True)
        summary_files = sorted((reference/dtype/"summary").glob("*.tsv.gz"))
        if {p.name for p in prepared.glob("*.tsv.gz")} != {p.name for p in summary_files} or len(summary_files) != 10:
            raise ValueError("Published summaries differ from the ten original estimator inputs")
        summaries = {}
        for path in summary_files:
            def read(p):
                return pd.read_csv(p,sep="\t",index_col=0,float_precision="round_trip")
            summaries[path.name] = delta(read(path),read(prepared/path.name))
        environment = {**os.environ, "CELLEX_PYTHON": str(work/"unavailable-python")}
        subprocess.run([*java,"score","--summaries",prepared,"--out",scored],env=environment,
                       check=True,capture_output=True)
        observed = tables(reference/dtype,scored)
        if any(v["different_finite"] for v in [*observed.values(),*summaries.values()]):
            raise ValueError("Prepared or saved-summary-only results differ from direct "+dtype)
        if "engine_used: native" not in (scored/"manifest.yaml").read_text().splitlines():
            raise ValueError("Expected the Python-independent native scoring engine")
        saved[dtype] = {"summary_tables":summaries,"native_scores":observed,"python_unavailable":True}
    damaged = work/"broken-preparation"
    shutil.copytree(prepared,damaged)
    with (damaged/"mean.tsv.gz").open("ab") as handle:
        handle.write(b"changed")
    rejected = work/"tamper-rejected"
    outcome = subprocess.run([*java,"score","--summaries",damaged,"--out",rejected],env=environment,
                             text=True,capture_output=True)
    if outcome.returncode != 2 or "Restore" not in outcome.stderr or list(rejected.glob("*.tsv.gz")):
        raise ValueError("Modified prepared matrix was not visibly rejected before publication")
    report={"status":"passed","jar_sha256":file_sha(jar),"engines":["default auto","explicit hybrid","explicit original"],
            "compared_cells":sum(s["cells"] for x in results.values() for s in x.values()),"comparisons":results,
            "prepare_score":saved,"modified_summary_manifest_check":{"exit_code":2,"action_visible":True,"no_score_tables":True}}
    (work/"ORIGINAL-PACKAGED.json").write_text(json.dumps(report,indent=2)+"\n")
    print("Exact packaged result cells", report["compared_cells"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="action",required=True)
    d=sub.add_parser("diagnose")
    d.add_argument("workspace",type=Path)
    d.add_argument("new_receipt",type=Path)
    q=sub.add_parser("qualify")
    q.add_argument("jar",type=Path)
    q.add_argument("reference",type=Path)
    q.add_argument("new_dir",type=Path)
    o=p.parse_args()
    if o.action=="diagnose":
        diagnose(o.workspace,o.new_receipt)
    else:
        qualify(o.jar,o.reference,o.new_dir)
