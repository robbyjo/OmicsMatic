"""Compare publisher-supplied MAGMA results, direct R fits and Java-packaged R results."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from original_packaged import cases

FIELDS = ("Celltype", "TYPE", "OBS_GENES", "BETA", "BETA_STD", "SE", "P", "log10p")
NUMERIC = FIELDS[2:]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(left, right):
    def rows(path):
        with path.open() as f:
            r = list(csv.DictReader(f, delimiter="\t"))
        if not r or len({x["Celltype"] for x in r}) != len(r):
            raise ValueError(f"Empty or duplicate cell type in {path}")
        return {x["Celltype"]:x for x in r}

    a,b = rows(left),rows(right)
    if a.keys() != b.keys():
        raise ValueError(f"Cell-type identities differ in {left} and {right}")
    differences = {k:0 for k in FIELDS}
    max_error = {k:0.0 for k in NUMERIC}
    for name in a:
        for k in FIELDS:
            x,y = a[name][k],b[name][k]
            if k in NUMERIC:
                x,y = float(x),float(y)
                if not math.isfinite(x) or not math.isfinite(y):
                    raise ValueError(f"Nonfinite {k} in {name}")
                max_error[k] = max(max_error[k], abs(x-y))
            differences[k] += int(x != y)
    return dict(rows=len(a), sorted_cell_types=sorted(a),
                order_equal=list(a)==list(b), differences=differences,
                max_absolute_difference=max_error, all_scientific_fields_equal=not any(differences.values()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--runtime", type=Path, required=True)
    p.add_argument("--packaged", type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    s = args.scratch.resolve()
    if args.packaged and not args.jar: p.error("--packaged requires --jar")
    published = s/"published-results"
    published.mkdir(exist_ok=True)
    env = dict(os.environ, R_LIBS_USER=str(args.runtime.resolve()/"Rlib"))
    export = """
args<-commandArgs(TRUE)
a<-MAGMA.Celltyping::enrichment_results[[1L]]
for(mode in c("linear","top10")) {
 x<-a[[if(mode=="linear") "ctAssocsLinear" else "ctAssocsTop"]]
 stopifnot(as.character(x$magma_version)=="1.10",x$total_baseline_tests_performed==55)
 for(i in 1:2) write.table(x[[i]]$results,file.path(args[1],sprintf("%s-level%s-results.tsv",mode,i)),
         quote=FALSE,sep="\\t",row.names=FALSE)
}
"""
    subprocess.run(["Rscript","--vanilla","-e",export,str(published)], env=env,check=True)
    controls = {}
    inventories = {}
    for profile, levels in (("canonical",2),("Zeisel2015",2),("AIBS",1)):
        direct = s/("direct-"+profile)
        controls[profile] = {}
        inventories[profile] = {}
        for mode in ("linear","top10"):
            for level in range(1, levels+1):
                key = f"{mode}-level{level}"
                table = direct/(key+"-results.tsv")
                with table.open() as f:
                    rows = list(csv.DictReader(f,delimiter="\t"))
                inventories[profile][key] = dict(tests=len(rows), observed_gene_range=[
                    min(int(x["OBS_GENES"]) for x in rows),max(int(x["OBS_GENES"]) for x in rows)],
                    minimum_p=min(float(x["P"]) for x in rows), maximum_p=max(float(x["P"]) for x in rows),
                    input_sha256=digest(direct/(key+"-input.txt")),
                    gsa_sha256=digest(direct/(key+".gsa.out")), results_sha256=digest(table))
                if profile != "AIBS":
                    controls[profile][key] = compare(published/table.name,table)
    source_control_pass = all(v["all_scientific_fields_equal"] for v in controls["canonical"].values())
    result = dict(status="PASS" if source_control_pass else "FAIL", canonical_source_control=controls["canonical"],
                  release_preconverted_sensitivity=controls["Zeisel2015"], direct_inventories=inventories)
    if args.packaged:
        result["packaged_jar_sha256"] = digest(args.jar)
        runs = {}
        for name,(profile,level,_,species,prepared) in cases(s).items():
            dst = args.packaged/name
            status = json.loads((dst/"analysis-status.json").read_bytes())
            checks = {}
            direct = s/("direct-"+profile)
            for mode in ("linear","top10"):
                a = direct/f"{mode}-level{level}-results.tsv"
                b = dst/f"original/{mode}-results.tsv"
                check = compare(a,b)
                inputs = [direct/f"{mode}-level{level}-input.txt",dst/f"original/{mode}-gene-input.tsv"]
                finals = list((dst/"original").rglob(f"*.{mode}.*.gsa.out"))
                if len(finals)!=1: raise ValueError(f"Incorrect number of {mode} raw MAGMA results")
                original_gsa = direct/f"{mode}-level{level}.gsa.out"
                check["original_input_sha256"] = digest(inputs[0])
                check["packaged_input_sha256"] = digest(inputs[1])
                check["original_gsa_sha256"] = digest(original_gsa)
                check["packaged_gsa_sha256"] = digest(finals[0])
                check["identical_input_bytes"] = inputs[0].read_bytes()==inputs[1].read_bytes()
                check["identical_gsa_bytes"] = original_gsa.read_bytes()==finals[0].read_bytes()
                checks[mode] = check
                with b.open() as handle:
                    levels = {int(x["input_level"]) for x in csv.DictReader(handle,delimiter="\t")}
                if levels != {level}: raise ValueError(f"Input level provenance differs in {b}")
            passes = all(x["all_scientific_fields_equal"] and x["identical_input_bytes"] and x["identical_gsa_bytes"]
                         for x in checks.values()) and status["exit_code"]==0
            runs[name] = dict(status="PASS" if passes else "FAIL", source=profile, level=level,
                              prepared=prepared, species=species, adapter_status=status, modes=checks)
        result["packaged_runs"] = runs
        if any(r["status"]!="PASS" for r in runs.values()): result["status"]="FAIL"
    with args.out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    if result["status"]!="PASS": raise SystemExit(1)


if __name__=="__main__":
    main()
