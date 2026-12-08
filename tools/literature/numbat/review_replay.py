"""Check all native concordance outputs against the already qualified scientific bytes."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--stage",type=Path,required=True)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--expected-sha256",required=True)
    parser.add_argument("--receipt",choices=["REVIEW-FINAL.json","REVIEW-RELEASE.json"],default="REVIEW-FINAL.json")
    args=parser.parse_args()
    root=args.stage.resolve(); jar=args.jar.resolve()
    primary=json.loads((root/"REVIEW-COMPARISON.json").read_bytes())
    assert primary["status"]=="PASS" and digest(jar)==args.expected_sha256
    target=root/"replay"/args.expected_sha256
    target.mkdir(parents=True,exist_ok=False)
    comparisons=0
    with (root/"profiles.tsv").open() as source:
        profiles=list(csv.DictReader(source,delimiter="\t"))
    for item in profiles:
        dest=target/item["profile"]
        command=["java","-jar",str(jar),"numbat","compare-calls","--truth",str(root/"derived"/item["truth"]),
                 "--calls",str(root/"derived"/item["calls"]),"--state",item["state"],"--out",str(dest)]
        if item["gaps"]!="release":command.extend(["--gaps",item["gaps"]])
        with (target/(item["profile"]+".log")).open("w") as log:
            subprocess.run(command,stdout=log,stderr=log,check=True)
        for name in ("chromosomes.tsv","summary.tsv"):
            assert digest(dest/name)==digest(root/"packaged"/item["profile"]/name)
            comparisons+=1
    assert len(profiles)==primary["profiles"] and comparisons==2*len(profiles)
    report=dict(status="PASS",jar_sha256=args.expected_sha256,original_comparison_jar_sha256=primary["jar_sha256"],
                profiles=len(profiles),identical_scientific_tables=comparisons,
                scope="Final packaged output compared by full bytes with all original-R-qualified, privately retained tables.")
    (root/args.receipt).write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__": main()
