"""Restore the existing public 1000 Genomes CEU array panel and GRCh37 genetic map."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def restore(manifest, destination):
    records = json.loads(manifest.read_bytes())
    destination.mkdir(exist_ok=True)
    for name in ("ceu-array.vcf.gz","ceu.map"):
        source = records[name]
        if not source["full_generation_readback"] or not str(source["generation"]).isdigit():
            raise ValueError("Expected a previously verified generation for "+name)
        uri = source["uri"]+"#"+str(source["generation"])
        path = destination/name
        if path.exists():
            data=path.read_bytes()
        else:
            data=subprocess.check_output(["gcloud","storage","cat",uri])
        if len(data)!=source["bytes"] or hashlib.sha256(data).hexdigest()!=source["sha256"]:
            raise ValueError("Public reference has unexpected bytes: "+name)
        if not path.exists():
            with path.open("xb") as dest:
                dest.write(data)
        print(name,len(data),source["sha256"],uri)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    restore(args.manifest,args.destination)
