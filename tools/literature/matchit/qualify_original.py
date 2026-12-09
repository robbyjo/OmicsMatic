"""Compare an OmicsMatic JAR and a direct MatchIt call on the same published example.

Run once per release with its configured R library. The output contains aggregates
and digests. Individual matches remain in the user-selected validation directory.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


PROFILES = {
    "largest": [],
    "smallest": ["--ratio","2","--order","smallest","--discard","control","--calipers","age=0.25,educ=0.5"],
    "data": ["--ratio","2","--order","data","--discard","both","--calipers","age=3,educ=1","--std-caliper","false"],
}


def digest(path):
    checksum = hashlib.sha256()
    with Path(path).open("rb") as src:
        for chunk in iter(lambda: src.read(1024*1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--release",choices=["4.7.2","4.6.0","4.5.5"],required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--references",type=Path,required=True)
    parser.add_argument("--source-table",type=Path)
    parser.add_argument("--library",type=Path)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    references = json.loads(args.references.read_bytes())
    source = args.source_table
    if not source:
        source = args.out/"lalonde.tab"
        pinned = references["object"]+"#"+references["generation"]
        with source.open("xb") as out:
            subprocess.run(["gcloud","storage","cat",pinned],stdout=out,check=True)
    if source.stat().st_size != references["bytes"] or digest(source) != references["sha256"]:
        raise ValueError("Published example does not match the reference size or SHA-256")
    env = os.environ.copy()
    if args.library:
        env["R_LIBS_USER"] = str(args.library.resolve())
    direct = Path(__file__).with_name("direct_original.R")
    def run_r(op):
        subprocess.run([args.rscript,"--vanilla",direct,op,args.out,source,args.release],env=env,check=True)
    run_r("PREPARE")
    for name, options in PROFILES.items():
        invocation = [args.java,"-jar",args.jar,"matchit","original","--release",args.release,
                      "--data",args.out/"lalonde.tsv","--id","id","--treatment","treat",
                      "--covariates","age,educ,re74,re75","--rscript",args.rscript,
                      "--out",args.out/name/"packaged",*options]
        if args.library:
            invocation.extend(["--library",args.library])
        subprocess.run(invocation,env=env,check=True)
    run_r("COMPARE")
    with (args.out/"checks.tsv").open() as src:
        profiles = {r["profile"]:{k:int(v) for k,v in r.items() if k!="profile"}
                    for r in csv.DictReader(src,delimiter="\t")}
    assert set(profiles)==set(PROFILES)
    files = {}
    for profile, summary in profiles.items():
        folder = args.out/profile/"packaged"
        with (folder/"runtime.tsv").open() as src:
            metrics = {r["metric"]:r["value"] for r in csv.DictReader(src,delimiter="\t")}
        for key in ("pair_subclass_conflicts","matrix_weight_conflicts"):
            summary[key] = int(metrics[key])
        summary["max_matrix_weight_error"] = float(metrics["max_matrix_weight_error"])
        if summary["pair_subclass_conflicts"] or summary["matrix_weight_conflicts"]:
            assert "weights inconsistent" in (folder/"WARNINGS.md").read_text()
        for name in ("pairs.tsv","units.tsv","runtime.tsv"):
            path = args.out/profile/"packaged"/name
            files[path.relative_to(args.out).as_posix()] = digest(path)
    report = dict(status="PASS",reference_sha256=digest(source),jar_sha256=digest(args.jar),
                  release=args.release,runtime=subprocess.check_output([args.rscript,"--version"],stderr=subprocess.STDOUT,text=True).strip(),
                  profiles=profiles,output_sha256=files,
                  scripts_sha256={direct.name:digest(direct),Path(__file__).name:digest(__file__)})
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
