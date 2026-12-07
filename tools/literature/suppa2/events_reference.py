#!/usr/bin/env python3
"""Extract and restore-check the exact Ensembl 110 chromosome 19 exon reference used in the event comparison."""
import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

SOURCE = "https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz"
SOURCE_SHA256 = "507f418e7cb1cf8e10ecb6d35597a84a767f35cf7ad9236c81ec567055b0180f"
SUBSET_SHA256 = "e0e5dc9768a2e292266ef994931f0fbd25f748213d94e4ce3ab59989d918c985"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", required=True, type=Path)
    ap.add_argument("--directory", required=True, type=Path)
    ap.add_argument("--gcs-object", required=True)
    opts=ap.parse_args()
    assert digest(opts.source)==SOURCE_SHA256
    opts.directory.mkdir(exist_ok=True,parents=True)
    count=0
    with TemporaryDirectory(dir=opts.directory) as scratch:
        scratch=Path(scratch)
        subset=scratch/"chr19.110.exons.gtf"
        with gzip.open(opts.source,"rb") as src,subset.open("wb") as dst:
            for line in src:
                if line.startswith(b"19\t") and line.split(b"\t",3)[2]==b"exon":
                    dst.write(line)
                    count+=1
        assert count==85471 and digest(subset)==SUBSET_SHA256
        packed=scratch/(subset.name+".gz")
        with packed.open("wb") as raw,gzip.GzipFile(filename="",fileobj=raw, mode="wb",mtime=0) as compressed,subset.open("rb") as src:
            shutil.copyfileobj(src,compressed)
        def cli(*args,check=True):
            return subprocess.run(["gcloud","storage",*args],check=check,capture_output=True,text=True)
        def describe():
            return cli("objects","describe",opts.gcs_object,"--format=json",check=False)
        status=describe()
        if status.returncode:
            cli("cp","--if-generation-match=0",str(packed),opts.gcs_object)
            status=describe()
        status.check_returncode()
        remote=json.loads(status.stdout)
        generation=str(remote["generation"])
        restored=scratch/"readback.gz"
        cli("cp",opts.gcs_object+"#"+generation,str(restored))
        assert packed.stat().st_size==restored.stat().st_size and digest(packed)==digest(restored)
        receipt=dict(status="PASS",source_url=SOURCE,source_sha256=SOURCE_SHA256,subset="chromosome 19; exon rows only; original order",
                     exon_rows=count,gtf_sha256=SUBSET_SHA256,gtf_bytes=subset.stat().st_size,gcs=opts.gcs_object,generation=generation,
                     compressed_bytes=packed.stat().st_size,compressed_sha256=digest(packed),full_generation_readback=True,
                     restore="gcloud storage cp "+opts.gcs_object+"#"+generation+" chr19.110.exons.gtf.gz")
        (opts.directory/"EVENTS-REFERENCE.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print(json.dumps(receipt))


if __name__=="__main__":
    main()
