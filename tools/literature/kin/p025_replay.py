"""Fit a four-specimen, all-read KIN control and compare its six pairs with published P025 reports."""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from compare import check_hmm
from study_tables import compare, digest, FIELDS, key, tsv, write


def run(args):
    args.out.mkdir()
    prep = args.prepared.absolute()
    direct = args.out / "direct"
    packaged = args.out / "packaged"
    native = args.out / "native"
    env = os.environ.copy()
    env.update(PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env["PATH"] = str(args.python.absolute().parent) + os.pathsep + env["PATH"]
    native_cli = ["java","-jar",str(args.jar.absolute()),"kin"]
    jobs = [
        ("direct",[str(args.python.absolute().parent/"KIN"),"-I",str(prep),"-O",str(direct),"-c",str(args.cores),"-p","0.26"]),
        ("packaged",native_cli + ["infer","--input",str(prep),"--cores",str(args.cores),"--p0","0.26",
                                 "--python",str(args.python.absolute()),"--out",str(packaged)]),
        ("native",native_cli + ["summarize","--input",str(packaged/"results"),"--targets",str(prep/"target_samples.txt"),"--out",str(native)])]
    for name,cmd in jobs:
        with (args.out / (name+".log")).open("x") as log:
            subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    windows = np.loadtxt(prep/"chrm_list.csv",delimiter=",").shape[0]
    original_check = check_hmm(direct,packaged/"results",native,prep/"target_samples.txt",windows)
    out = args.out
    observed = tsv(direct/"KIN_results.csv")
    if len(observed) != 6 or not set(FIELDS).issubset(observed[0]):
        raise ValueError("Unexpected study control output schema or number of pairs.")
    projected = out / "all-reads-uncorrected.tsv"
    write(projected,FIELDS,[{f:r[f] for f in FIELDS} for r in observed])
    keys = {key(r) for r in observed}
    historical = []
    for method in ("authentict","hapcon"):
        source = tsv(args.tables/("specimen-all-"+method+".tsv"))
        common = [r for r in source if key(r) in keys]
        if not common:
            raise ValueError("No published P025 comparison pairs.")
        reference = out/("published-"+method+".tsv")
        write(reference,FIELDS[:10],common)
        historical.append(compare(args.jar,out,"versus-"+method,reference,projected))
    report = {"status":"PASS","jar_sha256":digest(args.jar),"upstream_commit":"730066c8d5da174692c5fc66b7a276147e3a705f",
              "comparison":original_check,"published_comparisons":historical,
              "limitations":["Subset of specimens and capture libraries; a different cohort defines noisy windows.",
                             "The study applied contamination correction to its all-read comparisons. This independent control uses zero correction.",
                             "The deposited on-target alignments do not identify the authors' historical KIN code revision."]}
    (out/"P025-REPLAY.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("prepared","tables","jar","python","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--cores",type=int,default=8)
    run(parser.parse_args())
