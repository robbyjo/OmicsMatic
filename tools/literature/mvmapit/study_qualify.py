"""Compare both original releases and the packaged Java routes on P242's 200-sample simulated data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

RELEASES=("2.0.3","2.0.4")
DESIGNS=("plain","adjusted","focal-adjusted")
TESTS=("default","normal","davies","hybrid")
# The approximate tail calculation is independently calibrated on the same weights.
P_TOL=2e-6
MOMENT_TOL=1e-9
R_TOL=1e-11

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def numeric(value):
    return math.nan if value in ("NA","NaN","") else float(value)

def delta(a,b,col):
    if len(a)!=len(b):
        raise ValueError("Row count mismatch")
    pairs=[(numeric(i[col]),numeric(j[col])) for i,j in zip(a,b)]
    finite=[abs(x-y) for x,y in pairs if math.isfinite(x) and math.isfinite(y)]
    return max(finite,default=None)

def nonfinite(data):
    mismatches=[]
    for i,row in enumerate(data["native"]):
        for field in ("p_value","pve"):
            values={engine:table[i][field] for engine,table in data.items()}
            if any(not math.isfinite(numeric(v)) for v in values.values()):
                mismatches.append(dict(variant=row["variant"],field=field,by_engine=values,
                                       status={e:t[i].get("status","direct R") for e,t in data.items()}))
    return mismatches

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--original-root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--comparison-only",action="store_true",help="Read existing, completed output directories")
    args=p.parse_args()
    stage=args.stage.resolve()
    out=args.out.resolve()
    panel=stage/"panel"
    jar=args.jar.resolve()
    if digest(jar)!=args.jar_sha256:
        raise ValueError("JAR digest mismatch")
    prep=json.loads((panel/"STUDY-INPUTS.json").read_bytes())
    for k,v in prep["normalized_input_sha256"].items():
        if digest(panel/k)!=v:
            raise ValueError("Source input checksum changed: "+k)
    if not args.comparison_only:
        out.mkdir(parents=True,exist_ok=False)
    all_ids=(panel/"variants.txt").read_text().splitlines()
    focal=(panel/"subset.txt").read_text().splitlines()
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",R_LIBS=str(args.original_root/"deps"))
    tasks=[(design,test,engine) for design in DESIGNS for test in TESTS for engine in ("native",*RELEASES)]
    def run(task):
        design,test,engine=task
        route="univariate" if engine=="native" else "univariate-original"
        cmd=["java","-jar",str(jar),"mvmapit",route,"--genotypes",str(panel/"genotypes.tsv"),
             "--phenotypes",str(panel/"phenotypes.tsv"),"--trait","trait"]
        if design!="plain":
            cmd+=["--covariates","X1,X2,X3,X4"]
        if design=="focal-adjusted":
            cmd+=["--variants",str(panel/"subset.txt")]
        if test!="default":
            cmd+=["--test",test]
        if engine!="native":
            cmd+=["--r-library",str(args.original_root/("lib"+engine.replace(".",""))),"--version",engine]
        prefix=design+"-"+test+"-"+engine
        with (out/(prefix+".log")).open("x") as log:
            subprocess.run(cmd+["--out",str(out/prefix)],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    if not args.comparison_only:
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(run,tasks))
    cases={}
    for design in DESIGNS:
        selected=focal if design=="focal-adjusted" else all_ids
        for test in TESTS:
            key=design+"-"+test
            data={}
            hashes={}
            for engine in ("native",*RELEASES):
                label=key+"-"+engine
                path=out/label/"results.tsv"
                result=rows(path)
                others=[r for r in result if r["variant"] not in selected]
                if others and any(r["status"]!="not-requested" or r["p_value"]!="NA" for r in others):
                    raise ValueError("Unexpected out-of-scope locus reported in "+label)
                kept=[r for r in result if r["variant"] in selected]
                if [r["variant"] for r in kept]!=selected or any(r["trait"]!="trait" for r in kept):
                    raise ValueError("Focal identity/order mismatch in "+label)
                data[engine]=kept
                hashes[engine]=digest(path)
                if engine!="native":
                    direct=stage/("verified-"+engine.replace(".",""))/(key+".tsv")
                    data["direct-"+engine]=rows(direct)
                    hashes["direct-"+engine]=digest(direct)
                    if [r["variant"] for r in data["direct-"+engine]]!=selected:
                        raise ValueError("Direct original locus set differs")
            def against_native(col):
                return max(delta(data["native"],data["direct-"+r],col) for r in RELEASES)
            def against_adapter(col):
                return max(delta(data[r],data["direct-"+r],col) for r in RELEASES)
            case=dict(markers=len(selected),nonfinite_results=nonfinite(data),source_background_markers=len(all_ids),covariates=0 if design=="plain" else 4,
                      native_original_max_abs_p=against_native("p_value"),native_original_max_abs_pve=against_native("pve"),
                      original_adapter_max_abs_p=against_adapter("p_value"),original_adapter_max_abs_pve=against_adapter("pve"),
                      release_max_abs_p=delta(data["direct-2.0.3"],data["direct-2.0.4"],"p_value"),
                      release_max_abs_pve=delta(data["direct-2.0.3"],data["direct-2.0.4"],"pve"),
                      n_nominal=sum(float(r["p_value"])<.05 for r in data["direct-2.0.3"]),
                      nominal_identity_all_engines=all([r["variant"] for r in data["native"] if numeric(r["p_value"])<.05]==
                             [r["variant"] for r in values if numeric(r["p_value"])<.05] for values in data.values()),
                      output_sha256=hashes)
            if test in ("default","normal"):
                case["native_original_204_max_abs_interaction_variance"]=delta(data["native"],data["2.0.4"],"interaction_variance")
                case["native_original_204_max_abs_normal_se"]=delta(data["native"],data["2.0.4"],"normal_se")
            case["pass"]=(not case["nonfinite_results"] and case["nominal_identity_all_engines"] and case["native_original_max_abs_p"]<=P_TOL
                          and case["native_original_max_abs_pve"]<=MOMENT_TOL and case["original_adapter_max_abs_p"]<=R_TOL
                          and case["original_adapter_max_abs_pve"]<=R_TOL and case["release_max_abs_p"]<=R_TOL
                          and case["release_max_abs_pve"]<=R_TOL and case.get("native_original_204_max_abs_interaction_variance",0)<=MOMENT_TOL
                          and case.get("native_original_204_max_abs_normal_se",0)<=MOMENT_TOL)
            cases[key]=case
    identical_defaults={}
    for design in DESIGNS:
        identical_defaults[design]=cases[design+"-default"]["output_sha256"]==cases[design+"-normal"]["output_sha256"]
    passed=all(v["pass"] for v in cases.values()) and all(identical_defaults.values())
    receipt=dict(status="PASS" if passed else "REVIEW",jar_sha256=args.jar_sha256,
                 nonfinite_variant_fields=sum(len(c["nonfinite_results"]) for c in cases.values()),
                 input_receipt_sha256=digest(panel/"STUDY-INPUTS.json"),source_releases=list(RELEASES),cases=cases,
                 tolerance=dict(p_value=P_TOL,moments=MOMENT_TOL,original=R_TOL),default_identical_to_normal=identical_defaults,
                 recalculated_control="P242 archived SME simulated software panel",published_UKB_MAPIT_recomputed=False)
    path=out/"STUDY-QUALIFICATION.json"
    path.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n",encoding="utf8")
    if not passed:
        raise SystemExit("Review marked cases; source results and numerical discrepancies have been retained")

if __name__=="__main__":
    main()
