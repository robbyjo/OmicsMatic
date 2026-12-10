#!/usr/bin/env python3
"""Qualify the R TEMR adapter against independent original calls. Outputs contain aggregate results only."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

from install_original import SOURCES, acquire, sha

HERE=Path(__file__).resolve().parent
EXAMPLE_FILES={
    "two ancestries/code202401200830.R":"659c9de80583b885b0588cdd98eb280a5c26b2e4b11e4ba2db46dfc04e037da0",
    "multiple ancestries/code20240227_0902.R":"8dce62acc1ea01530766687718eb38f55342f82395e8e8faeb14072d1fc85d6f"
}


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def run(cmd,log,expected=0):
    with log.open("wb") as f:
        proc=subprocess.run([str(x) for x in cmd],stdout=f,stderr=subprocess.STDOUT)
    if proc.returncode!=expected:
        raise RuntimeError(f"{cmd[0]} exited {proc.returncode}, expected {expected}; inspect {log}")


def prepare(args):
    args.work.mkdir()
    sim=acquire("TEMR_Simul",args.work)
    for name,digest in EXAMPLE_FILES.items():
        if sha(sim/name)!=digest:
            raise ValueError("Wrong author simulation file: "+name)
    args.direct.mkdir()
    run([args.rscript,"--vanilla",HERE/"original_controls.R",args.library,sim,args.direct],args.work/"direct.log")


def verify(args):
    stage=args.work/"packaged"
    stage.mkdir()
    jar=args.jar.resolve()
    result={"source_repository":"https://github.com/hhoulei/TEMR","runtime_version":"0.1.0",
            "source_commit":SOURCES["TEMR"][0],"original_source_archive_sha256":SOURCES["TEMR"][1],
            "simulation_source_commit":SOURCES["TEMR_Simul"][0],"simulation_archive_sha256":SOURCES["TEMR_Simul"][1],
            "author_simulation_sources":EXAMPLE_FILES,"jar_sha256":sha(jar),"scenarios":{},
            "simulation_auxiliary_information":"The authors' data generators omit exposure SE. The package comparisons "
            "use fixed SE_X=0.02 for those simulations. Their separate simulation likelihoods use known generating "
            "nuisance effects and their own uncertainty construction."}
    scenarios=table(args.direct/"scenarios.tsv")
    for s in scenarios:
        name=s["name"]
        inputs=args.direct/name
        dest=stage/name
        flags=["--instruments",inputs/"instruments.tsv","--populations",s["populations"],"--method",s["method"],
               "--seed",s["seed"],"--library",args.library,"--rscript",args.rscript,"--out",dest]
        if s["rho"]=="supplied":
            flags+=["--rho",inputs/"rho.tsv"]
        code=int(s["direct_status"])
        run(["java","-jar",jar,"temr","fit-original",*flags],stage/(name+".log"),code)
        status=json.loads((dest/"analysis-status.json").read_text())
        assert status["exit_code"]==code
        summary=dict(s)
        if code==0:
            summary["target_estimates"]=table(dest/"temr.tsv")
            pcs=table(dest/"population-estimates.tsv")
            selected=[r["population"] for r in pcs if r["method"]=="Final"
                      and any(e["population"]==r["population"] and e["method"]=="Egger" and e["beta"]==r["beta"]
                              and e["se"]==r["se"] for e in pcs)]
            summary["populations_with_final_equal_to_egger"]=selected
            summary["upstream_warning_file"]=(dest/"upstream-warnings.txt").is_file()
            if s["direct_warnings"]:
                assert (dest/"WARNINGS.md").exists()
            result["runtime_versions"]=table(dest/"runtime.tsv")
        else:
            summary["warning"]=" ".join((dest/"WARNINGS.md").read_text().split())
            assert "FAIL2" in summary["warning"] and not (dest/"temr.tsv").exists()
        result["scenarios"][name]=summary
    first=scenarios[0]
    sample=args.direct/first["name"]/"instruments.tsv"
    for key,library,rscript in [("missing-library",stage/"absent-library",args.rscript),
                                 ("missing-rscript",args.library,stage/"absent-rscript")]:
        dest=stage/key
        run(["java","-jar",jar,"temr","fit-original","--library",library,"--rscript",rscript,
             "--instruments",sample,"--populations",first["populations"],"--out",dest],stage/(key+".log"),3)
        assert "SKIP3" in (dest/"WARNINGS.md").read_text() and not (dest/"temr.tsv").exists()
    result["missing_prerequisite_exit_3"]=["missing pinned private library","unavailable Rscript"]
    run([args.rscript,"--vanilla",HERE/"original_compare.R",args.direct,stage],stage/"compare.log")
    comparisons=table(stage/"all-fields.tsv")
    for c in comparisons:
        result["scenarios"][c["scenario"]]["direct_vs_packaged"]={k:v for k,v in c.items() if k!="scenario"}
    result["successful_direct_and_packaged_cases"]=len(comparisons)
    result["original_errors_reproduced"]=len(scenarios)-len(comparisons)
    result["numeric_fields_compared_in_rds_and_tsv"]=sum(int(i["numeric_fields"]) for i in comparisons)
    result["maximum_scaled_error"]=max(float(i["max_scaled_error"]) for i in comparisons)
    result["original_simulation_likelihoods"]=table(args.direct/"simulation-likelihoods.tsv")
    args.receipt.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print({k:result[k] for k in ("successful_direct_and_packaged_cases","original_errors_reproduced",
                                  "numeric_fields_compared_in_rds_and_tsv","maximum_scaled_error")})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","verify"])
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--direct",type=Path,help="existing direct controls, default WORK/direct")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    a.library=a.library.resolve()
    a.work=a.work.resolve()
    a.direct=(a.direct or a.work/"direct").resolve()
    if a.phase=="direct":
        prepare(a)
    else:
        if not a.jar or not a.jar_sha256 or sha(a.jar)!=a.jar_sha256 or not a.receipt or a.receipt.exists():
            p.error("Supply an existing qualified JAR, its exact digest, and a new receipt")
        if a.direct!=a.work/"direct":
            a.work.mkdir(exist_ok=True)
        verify(a)


if __name__=="__main__":
    os.umask(0o077)
    main()
