"""Recover and pin the six published v1 NicheNet data objects used in the retrospective analysis."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import requests

NAMES = ["ligand_target_matrix.rds", "lr_network.rds", "weighted_networks.rds",
         "expression_settings.rds", "hnscc_expression.rds", "pemt_signature.txt"]
DOI = "10.5281/zenodo.3260758"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/nichenet/zenodo-3260758/"


def digest(path, algorithm):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def collect(root, pin):
    response = requests.get("https://zenodo.org/api/records/3260758", timeout=60)
    response.raise_for_status()
    record = response.json()
    assert record["metadata"]["license"]["id"] == "cc-by-4.0"
    source = {x["key"]: x for x in record["files"]}
    directory = root/"refs"
    directory.mkdir(exist_ok=True, parents=True)

    def recover(name):
        obj = source[name]
        md5 = obj["checksum"].split(":")[1]
        path = directory/name
        if not path.exists():
            tmp = path.with_suffix(path.suffix+".part")
            with requests.get(obj["links"]["self"], stream=True, timeout=150) as response:
                response.raise_for_status()
                with tmp.open("wb") as stream:
                    for block in response.iter_content(2**20):
                        stream.write(block)
            assert tmp.stat().st_size==obj["size"] and digest(tmp,"md5")==md5
            tmp.replace(path)
        assert path.stat().st_size==obj["size"] and digest(path,"md5")==md5
        sha = digest(path,"sha256")
        entry = dict(name=name,bytes=path.stat().st_size,doi=DOI,source=obj["links"]["self"],
                     publisher_md5=md5,sha256=sha,license="CC BY 4.0")
        if pin:
            uri = PREFIX+name
            cp = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],capture_output=True,text=True)
            if cp.returncode and not any(s in cp.stderr.lower() for s in ("412","conditionnotmet","precondition")):
                raise RuntimeError(cp.stderr)
            generation=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
            assert generation.isdigit()
            pinned=uri+"#"+generation
            with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
                assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha and proc.wait()==0
            entry.update(uri=uri,generation=generation,full_readback=True,restore=["gcloud","storage","cp",pinned,name])
        return entry

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        entries=list(pool.map(recover,NAMES))
    if pin:
        (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=entries),indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path);parser.add_argument("--pin",action="store_true")
    args=parser.parse_args();collect(args.root,args.pin)
