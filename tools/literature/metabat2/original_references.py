"""Create and fully read back immutable recovery objects for the historical software and two public WGS runs."""

import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import quote

import requests

from original_install import COMMIT, PACKAGE, SOURCE


READS = ("SRR21512102", "SRR9843033")
BUCKET = "fhs-data"
PREFIX = "joehanes/omicsmatic/references/metabat2/original-freshwater-v1/"
FIELDS = "run_accession,study_accession,experiment_title,sample_title,library_layout,fastq_bytes,fastq_ftp,fastq_md5"


def fingerprints(chunks):
    sha, md5, count = hashlib.sha256(), hashlib.md5(), 0
    for block in chunks:
        sha.update(block)
        md5.update(block)
        count += len(block)
    return dict(bytes=count, sha256=sha.hexdigest(), md5=md5.hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--freshwater-references", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists():
        raise FileExistsError(a.out)
    software = {"metabat-v2.12.1.tar.gz": ("https://bitbucket.org/berkeleylab/metabat/get/" + COMMIT + ".tar.gz", SOURCE),
                "metabat2-2.12.1-1.tar.bz2": ("https://conda.anaconda.org/bioconda/linux-64/metabat2-2.12.1-1.tar.bz2", PACKAGE)}
    wanted = {n: dict(source_url=u, sha256=h) for n,(u,h) in software.items()}
    for accession in READS:
        name = accession + ".json"
        source = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + accession + "&result=read_run&fields=" + FIELDS + "&format=json"
        metadata = requests.get(source, timeout=60)
        metadata.raise_for_status()
        current, = metadata.json()
        local, = json.loads((a.inputs / name).read_bytes())
        assert local == current and current["run_accession"] == accession
        wanted[name] = dict(source_url=source, sha256=hashlib.sha256((a.inputs / name).read_bytes()).hexdigest())
        for path, expected, size in zip(current["fastq_ftp"].split(";"),current["fastq_md5"].split(";"),current["fastq_bytes"].split(";")):
            wanted[path.rsplit("/",1)[1]] = dict(source_url="http://" + path, md5=expected, bytes=int(size))
    token = subprocess.check_output(["gcloud", "auth", "print-access-token"], text=True, timeout=60).strip()
    headers = {"Authorization": "Bearer " + token}
    def verify(item):
        name, expected = item
        file = a.inputs / name
        assert file.resolve(strict=True).parent == a.inputs.resolve() and not file.is_symlink()
        with file.open("rb") as stream:
            local = fingerprints(iter(lambda: stream.read(1<<20), b""))
        assert all(local[k] == v for k,v in expected.items() if k != "source_url")
        obj = PREFIX + name
        endpoint = "https://storage.googleapis.com/storage/v1/b/" + BUCKET + "/o/" + quote(obj, safe="")
        meta = requests.get(endpoint, headers=headers, timeout=60)
        created = False
        if meta.status_code == 404:
            with file.open("rb") as fd:
                resp = requests.post("https://storage.googleapis.com/upload/storage/v1/b/" + BUCKET + "/o",
                                     params=dict(uploadType="media", name=obj, ifGenerationMatch="0"), data=fd,
                                     headers={**headers,"Content-Type":"application/octet-stream"}, timeout=600)
            if resp.status_code == 412:
                meta = requests.get(endpoint, headers=headers, timeout=60)
            else:
                resp.raise_for_status()
                meta = resp
                created = True
        meta.raise_for_status()
        info = meta.json()
        gen = info["generation"]
        assert gen.isdigit() and info["bucket"] == BUCKET and info["name"] == obj and int(info["size"]) == local["bytes"]
        assert base64.b64decode(info["md5Hash"]).hex() == local["md5"]
        with requests.get(endpoint, headers=headers, params=dict(alt="media", generation=gen), stream=True, timeout=120) as read:
            read.raise_for_status()
            read.raw.decode_content = False
            check = fingerprints(iter(lambda: read.raw.read(1<<20), b""))
        assert check == local
        uri = "gs://" + BUCKET + "/" + obj
        print(name,gen,local["bytes"],flush=True)
        return name,dict(**local, source_url=expected["source_url"], uri=uri, generation=gen, crc32c=info["crc32c"],
                         full_generation_readback_verified=True,created_if_generation_match_zero=created)
    with ThreadPoolExecutor(max_workers=3) as pool:
        verified = dict(pool.map(verify, wanted.items()))
    inherited = json.loads(a.freshwater_references.read_text())
    reused = {}
    for label, value in inherited["metadata"]["taxa"].items():
        name = value["genomic_gzip_name"]
        want = inherited["files"][name]
        assert want["full_generation_readback_verified"]
        with (a.inputs / name).open("rb") as stream:
            local = fingerprints(iter(lambda:stream.read(1<<20), b""))
        assert local["sha256"] == want["sha256"] and local["bytes"] == want["bytes"]
        reused[label] = dict(filename=name, **want)
    status = dict(status="PASS", files=verified, reused_original_freshwater_FASTAs=reused,
                  parent_reference_receipt="../drep/ORIGINAL-REFERENCES.json", checked_utc=datetime.now(timezone.utc).isoformat(),
                  existing_objects_overwritten_or_deleted=False, derived_scientific_outputs_uploaded=False)
    a.out.write_text(json.dumps(status, indent=2)+"\n")


if __name__ == "__main__":
    main()
