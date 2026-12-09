"""Freeze or restore the five public genetics references for the allele encoding controls."""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import subprocess

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gwas-sumstats-harmoniser/independent-ms-alleles-v1"
PLOS = "https://journals.plos.org/plosone/article/file?"
SOURCES = {
    "study.xml": PLOS+"id=10.1371/journal.pone.0004137&type=manuscript",
    "genotypes.doc": PLOS+"type=supplementary&id=info:doi/10.1371/journal.pone.0004137.s002",
    "madrid.tsv": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2987360/#tbl1",
    "placements.json": "https://rest.ensembl.org/variation/homo_sapiens",
    "palindromic.json": "https://rest.ensembl.org/variation/homo_sapiens/rs11594656",
}


def describe(uri):
    return json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))


def fetch(row):
    pinned = row["object"]+"#"+row["generation"]
    data = subprocess.check_output(["gcloud","storage","cat",pinned])
    if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError("Reference size or SHA-256 differs: "+pinned)
    return data


def freeze(folder, manifest):
    records = []
    for name, source in SOURCES.items():
        uri = PREFIX+"/"+name
        file = folder/name
        data = file.read_bytes()
        # Existing objects must match the local inputs. Never replace a stored generation.
        attempt = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],
                                 capture_output=True,text=True)
        if attempt.returncode and "412" not in attempt.stderr and "precondition" not in attempt.stderr.lower():
            raise RuntimeError(attempt.stderr)
        meta = describe(uri)
        row = dict(filename=name,source=source,object=uri,generation=str(meta["generation"]),
                   bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
        if int(meta["size"]) != len(data) or fetch(row) != data:
            raise ValueError("Stored reference differs: "+name)
        records.append(row)
    evidence = dict(verified_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                    ensembl_assembly="GRCh38", madrid_extraction="Madrid rows TT, TA and AA in Table 1, manually transcribed",
                    ensembl_post_ids=sorted(json.loads((folder/"placements.json").read_text())),
                    records=records)
    with manifest.open("x") as out:
        json.dump(evidence,out,indent=2)
        out.write("\n")


def restore(folder,manifest):
    records=json.loads(manifest.read_text())["records"]
    if {r["filename"] for r in records} != set(SOURCES) or len(records) != len(SOURCES):
        raise ValueError("Unexpected reference inventory")
    folder.mkdir(exist_ok=True)
    for r in records:
        name=r["filename"]
        if r["object"] != PREFIX+"/"+name or not r["generation"].isdigit():
            raise ValueError("Invalid reference pointer: "+name)
        data=fetch(r)
        target=folder/name
        if target.exists():
            if target.read_bytes() != data:
                raise FileExistsError(target)
        else:
            with target.open("xb") as out:
                out.write(data)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=("freeze","restore"))
    parser.add_argument("folder",type=Path)
    parser.add_argument("manifest",type=Path)
    args=parser.parse_args()
    (freeze if args.operation=="freeze" else restore)(args.folder,args.manifest)
