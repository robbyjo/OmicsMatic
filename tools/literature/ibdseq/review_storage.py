"""Pin reusable public IBDseq validation references and retain measured results privately."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

from review_panel import PED, VCF, sha
from review_profiles import PROFILES, SUFFIX

GCS = "gs://fhs-data/joehanes/omicsmatic/references/ibdseq/validation-1000g/"


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def pin(item):
    path, source = item
    digest = sha(path)
    size = path.stat().st_size
    uri = GCS + path.name
    copy = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                          capture_output=True, text=True)
    if copy.returncode and not any(s in copy.stderr.lower() for s in ("412", "precondition", "conditionnotmet")):
        raise RuntimeError(copy.stderr)
    generation = subprocess.check_output(
        ["gcloud","storage","objects","describe",uri,"--format=value(generation)"], text=True).strip()
    assert generation.isdigit()
    object_id = uri + "#" + generation
    observed = hashlib.sha256()
    seen = 0
    with subprocess.Popen(["gcloud","storage","cat",object_id], stdout=subprocess.PIPE) as read:
        for block in iter(lambda: read.stdout.read(65536), b""):
            seen += len(block)
            observed.update(block)
        assert read.wait() == 0
    assert observed.hexdigest() == digest and seen == size
    return dict(source=source,uri=uri,generation=generation,bytes=size,sha256=digest,
                full_readback=True,restore=["gcloud","storage","cp",object_id,path.name])


def references(root):
    pedigree = root/"panel"/"pedigree.txt"
    index, = (root/"panel").glob("*.tbi")
    with ThreadPoolExecutor(max_workers=2) as pool:
        refs = list(pool.map(pin, [(pedigree, PED), (index, VCF+".tbi")]))
    save(root/"REVIEW-REFERENCES.json", {
        "status":"PASS","reusable_public_references":refs,
        "measured_genotype_recovery":"Restore the participant-level panel and scientific comparison files from the private verified archive in REVIEW-RETENTION.json."
    })


def archive(root, dest):
    os.umask(0o077)
    dest.mkdir(parents=True, exist_ok=True)
    items = []
    for name in ("subset.vcf.gz","genotypes.vcf.gz","measured.vcf.gz","mask-gq20.vcf.gz",
                 "metadata.json","samples.txt","selected-pedigrees.tsv"):
        items.append(root/"panel"/name)
    for lane in ("original","package"):
        items.append(root/(lane+"-comparison.json"))
        for case in PROFILES:
            for suffix in SUFFIX:
                items.append(root/lane/case/("segments."+suffix))
    items.extend(root/s for s in ("REVIEW-REFERENCES.json","REVIEW-PUBLICATION.json"))
    items.extend(sorted(root.glob("review_*.py")))
    inventory = {p.relative_to(root).as_posix():sha(p) for p in items}
    target = dest/"measured-22-trio-comparison.tar.gz"
    if not target.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as tmp:
            staging = Path(tmp.name)
        try:
            with tarfile.open(staging,"w:gz",compresslevel=3) as tar:
                for name in sorted(inventory):
                    tar.add(root/name,arcname=name,recursive=False)
            os.link(staging,target)
        finally:
            staging.unlink(missing_ok=True)
    with tarfile.open(target,"r|gz") as tar:
        observed = {m.name:hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest() for m in tar}
    assert observed == inventory
    archive_sha = sha(target)
    save(dest/"inventory.json",dict(archive_sha256=archive_sha,member_sha256=inventory))
    save(root/"REVIEW-RETENTION.json",dict(status="PASS",private_archive=str(target),archive_bytes=target.stat().st_size,
             archive_sha256=archive_sha,files=len(items),logical_bytes=sum(p.stat().st_size for p in items),
             full_member_readback=True,restore="Check the archive SHA-256, extract to a fresh directory and verify all members against the adjacent inventory.json."))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("op",choices=("archive","references"))
    p.add_argument("root",type=Path)
    p.add_argument("--destination",type=Path)
    a=p.parse_args()
    if a.op=="references":
        references(a.root.resolve())
    elif a.destination:
        archive(a.root.resolve(),a.destination.expanduser())
    else:
        p.error("archive requires --destination")
