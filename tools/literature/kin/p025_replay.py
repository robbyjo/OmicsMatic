"""Fit a four-specimen, all-read KIN control and compare its six pairs with published P025 reports."""
import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from compare import check_reports, files, REPORTS
from study_tables import compare, digest, FIELDS, key, tsv, write


def check_models(prep, direct, packaged, native):
    names = (prep/"target_samples.txt").read_text().splitlines()
    pairs = ["_._".join(p) for p in itertools.combinations(names,2)]
    totals = np.loadtxt(prep/"input_total_hmm.csv",delimiter=",")
    if totals.shape[1] != len(pairs):
        raise ValueError("Window matrix and target list disagree.")
    expected = {}
    for i, pair in enumerate(pairs):
        count = int(np.count_nonzero(totals[:,i] > 0))
        if count <= 10:
            raise ValueError("Insufficient overlapping windows for this study comparison.")
        expected["likfiles/"+pair+".csv"] = (10,)
        for model in ("un","deg5","deg4","deg3","gr","hsib","avu","sib","pc","id"):
            suffix = "/pw_"+pair+"/rel_"+model+".csv"
            expected["gammafiles"+suffix] = (count,3)
            expected["resfiles"+suffix] = (count,)
    if files(direct) != set(expected) | set(REPORTS) or files(direct) != files(packaged):
        raise ValueError("Study HMM results have unexpected files.")
    for name,shape in expected.items():
        if (direct/name).read_bytes() != (packaged/name).read_bytes():
            raise ValueError("Packaged HMM output differs from direct KIN: "+name)
        if np.loadtxt(direct/name,delimiter=",").shape != shape:
            raise ValueError("HMM output shape disagrees with this pair's overlapping windows: "+name)
    return {"pairs":len(pairs),"models":10,"prepared_windows":totals.shape[0],"hmm_files":len(expected),
            "hmm_values_byte_identical":sum(int(np.prod(s)) for s in expected.values()),
            "packaged_reports":check_reports(direct,packaged,pairs),"native_reports":check_reports(direct,native,pairs)}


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
    original_check = check_models(prep,direct,packaged/"results",native)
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
