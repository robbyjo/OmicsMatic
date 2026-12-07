"""Verify exact public source generations and retain aggregate scientific derivatives privately."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

BASE = "gs://fhs-data/joehanes/omicsmatic/references/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
# (relative GCS path, pre-existing generation if reusing, originating URL, SHA-256)
SOURCES = {
    "supplement.xlsx": ("deeprvat/p141-p154-studies-v1/41588_2024_1919_MOESM4_ESM.xlsx", "1796482773717502",
        PMC + "PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx", "9d788fe7a1b88001d3acd6db689bff876d8c94bb09124f81855e2bd36818b0c1"),
    "deeprvat-analysis.zip": ("deeprvat/p141-p154-studies-v1/deeprvat-analysis.zip", "1796482928177131",
        "https://zenodo.org/records/12742896/files/deeprvat-analysis.zip", "06fbaef3ac961f9c82fae9102c0bce2c3f95f792974d59ed54544a3151639afe"),
    "supplement.pdf": ("deepripe/human-studies-v1/P154-supp.pdf", "1796597342684225",
        PMC + "PMC11525182.1/41588_2024_1919_MOESM1_ESM.pdf", "b2b1c597f8706578a5e81db0e37bb0b44c643c87067d155f884a25b751e843c1"),
    "paper.pdf": ("staar/P154/paper.pdf", None, PMC + "PMC11525182.1/PMC11525182.1.pdf",
        "bde461d73e2cd85fb0950440cb64698f659d1cd5925d4e93a452afce6844002d"),
    "topmed-tables.xlsx": ("staar/P154/topmed-tables.xlsx", None, PMC + "PMC7483769.1/NIHMS1609187-supplement-2.xlsx",
        "235b38f964914e99770a9eb7de078a171f5ff2c922c2bcb7ae1883b620e84eb5")
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def reference(work, name):
    relative, pin, url, expected = SOURCES[name]
    path, uri = work / name, BASE + relative
    if digest(path) != expected:
        raise ValueError("Unexpected source content: " + name)
    describe = ["gcloud", "storage", "objects", "describe", uri + ("#" + pin if pin else ""), "--format=json"]
    status = subprocess.run(describe, capture_output=True)
    if status.returncode:
        if pin or not any(s in status.stderr.lower() for s in [b"not found", b"does not exist", b"404", b"matched"]):
            raise RuntimeError(status.stderr.decode())
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=True)
        status = subprocess.run(describe, capture_output=True, check=True)
    meta = json.loads(status.stdout)
    generation = str(meta["generation"])
    if not generation.isdigit() or (pin and generation != pin) or int(meta["size"]) != path.stat().st_size:
        raise ValueError("Unexpected generation or size: " + name)
    version = uri + "#" + generation
    with subprocess.Popen(["gcloud", "storage", "cat", version], stdout=subprocess.PIPE) as proc:
        checked = hashlib.file_digest(proc.stdout, "sha256").hexdigest()
        if proc.wait() or checked != expected:
            raise RuntimeError("Complete generation checksum did not match: " + name)
    return dict(name=name, uri=uri, generation=generation, source=url, bytes=path.stat().st_size,
                sha256=checked, restore=["gcloud", "storage", "cp", version, name])


def main(args):
    if args.operation == "references":
        with ThreadPoolExecutor(max_workers=3) as pool:
            refs = list(pool.map(lambda n: reference(args.work, n), SOURCES))
        result = dict(status="PASS", complete_generation_readback=True, references=refs)
    else:
        if not args.archive:
            raise ValueError("Supply the private scientific archive")
        os.umask(0o077)
        args.archive.mkdir(parents=True, exist_ok=True, mode=0o700)
        refs = json.loads((args.work / "STUDY-REFERENCES.json").read_bytes())["references"]
        keys = ["study/STUDY-TABLES.json", "study/STUDY-FIGURES.json", "study/figure2-replication-ranks.tsv",
                "study/figure4c-STAAR-binary.tsv", "study/binary-case-counts.tsv", "study/topmed-s5-certified.tsv",
                "original/source.tsv", "original/paper-wide.tsv", "native/source/gene-tests.tsv", "native/paper-wide/gene-tests.tsv",
                "STUDY-NATIVE.json"]
        files = []
        for key in keys:
            source, target = args.work / key, args.archive / key
            target.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
            if not target.exists():
                with source.open("rb") as reader, target.open("xb") as writer:
                    shutil.copyfileobj(reader, writer)
            if digest(target) != digest(source):
                raise ValueError("Private scientific result changed: " + key)
            files.append(dict(name=key, bytes=target.stat().st_size, sha256=digest(target)))
        inventory = dict(archive=str(args.archive), references=refs, products=files)
        dest = args.archive / "scientific-inventory.json"
        data = (json.dumps(inventory, indent=2) + "\n").encode()
        if not dest.exists():
            with dest.open("xb") as out:
                out.write(data)
        if dest.read_bytes() != data:
            raise ValueError("Private manifest changed")
        result = dict(status="PASS", public_reference_generations=len(refs), public_reference_bytes=sum(r["bytes"] for r in refs),
                      private_scientific_files=len(files), private_scientific_bytes=sum(r["bytes"] for r in files),
                      complete_reference_readback=True, complete_private_readback=True,
                      scope="Public study supplement and figure derivatives, independently checked TOPMed mask correction, aggregate numerical receipts.")
    args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=["references", "private"])
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--archive", type=Path)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
