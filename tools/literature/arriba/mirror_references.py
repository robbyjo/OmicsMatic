"""Create or verify exact public, human-only Arriba reference objects on the authorized GCE host."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import datetime
import hashlib
import json
import tarfile
from pathlib import Path
from urllib.parse import quote

import requests

from restore_runtime import ARCHIVES
from run_human_validation import ANNOTATION, ASSEMBLY, sha

BUCKET = "fhs-data"
DESTINATION = "joehanes/omicsmatic/references/arriba/human-cancer-v1/"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR064/SRR064286/"
ENSEMBL = "https://ftp.ensembl.org/pub/grch37/release-87/"
READS = {"SRR064286_1.fastq.gz": (403883822, "21f8139dc7dacd334c5e95603818c3c5"),
         "SRR064286_2.fastq.gz": (407709835, "0965072c114c6758666539a224652ec2")}


def members(group):
    if group == "reads":
        return [("reads/" + name, {"source_url": ENA + name, "ena_size": size, "ena_md5": md5,
                 "accession": "SRR064286", "role": "Original paired-end MCF-7 breast cancer cell-line RNA-seq"})
                for name, (size, md5) in READS.items()]
    if group == "genome":
        return [("refs/" + name, {"source_url": ENSEMBL + subdir + name, "ensembl_bsd_sum": check})
                for name, subdir, check in [(ASSEMBLY + ".gz", "fasta/homo_sapiens/dna/", "42797 849535"),
                                            (ANNOTATION + ".gz", "gtf/homo_sapiens/", "36102 41396")]]
    rows = []
    files = {"1.2.0": ["blacklist_hg19_hs37d5_GRCh37_2018-11-04.tsv.gz", "blacklist_hg38_GRCh38_2018-11-04.tsv.gz"],
             "2.3.0": ["blacklist_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz", "known_fusions_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz",
                       "protein_domains_hg19_hs37d5_GRCh37_v2.3.0.gff3"]}
    for v, databases in files.items():
        bundle = "arriba_v" + v
        url = "https://github.com/suhrig/arriba/releases/download/v" + v + "/" + bundle + ".tar.gz"
        names = [("refs/" + v + "/" + name, "database/" + name) for name in databases]
        names += [("controls/" + v + "/test/" + name, "test/" + name) for name in
                  ["read1.fastq.gz", "read2.fastq.gz", "fusions.tsv"]]
        for relative, member in names:
            rows.append((relative, {"source_url": url, "source_archive_sha256": ARCHIVES[v][0],
                                    "original_member": bundle + "/" + member}))
    return rows


def fingerprints(chunks):
    size = 0
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    for chunk in chunks:
        size += len(chunk)
        sha.update(chunk)
        md5.update(chunk)
    return size, sha.hexdigest(), md5.hexdigest()


def verify_release_members(work, items):
    for v, (archive_hash, _, _) in ARCHIVES.items():
        archive = work / "downloads" / ("arriba_v" + v + ".tar.gz")
        if sha(archive) != archive_hash:
            raise ValueError("Release archive SHA-256 mismatch: " + v)
        selected = {info["original_member"]: work / name for name, info in items if
                    info["source_archive_sha256"] == archive_hash}
        with tarfile.open(archive, "r|gz") as src:
            for member in src:
                if member.name in selected:
                    with src.extractfile(member) as f:
                        expected = fingerprints(iter(lambda: f.read(4 * 1024 ** 2), b""))[1]
                    if expected != sha(selected.pop(member.name)):
                        raise ValueError("Original release member mismatch: " + member.name)
        if selected:
            raise ValueError("Release members are missing: " + ", ".join(selected))


def mirror(work, item, *, destination=DESTINATION):
    name, provenance = item
    path = work / name
    with path.open("rb") as f:
        size, sha, md5 = fingerprints(iter(lambda: f.read(4 * 1024 ** 2), b""))
    if "ena_size" in provenance and (size, md5) != (provenance["ena_size"], provenance["ena_md5"]):
        raise ValueError("Files differ from the ENA run record: " + name)
    if "ensembl_bsd_sum" in provenance:
        import subprocess
        observed = subprocess.check_output(["sum", "-r", str(path)], text=True).split()[:2]
        if " ".join(observed) != provenance["ensembl_bsd_sum"]:
            raise ValueError("Files differ from Ensembl release 87 CHECKSUMS: " + name)
    token_response = requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",
                                  headers={"Metadata-Flavor": "Google"}, timeout=10)
    token_response.raise_for_status()
    auth = {"Authorization": "Bearer " + token_response.json()["access_token"], "Accept-Encoding": "identity"}
    object_name = destination + name
    endpoint = "https://storage.googleapis.com/storage/v1/b/" + BUCKET + "/o/" + quote(object_name, safe="")
    metadata = requests.get(endpoint, headers=auth, timeout=60)
    if metadata.status_code == 404:
        upload = "https://storage.googleapis.com/upload/storage/v1/b/" + BUCKET + "/o"
        with path.open("rb") as f:
            response = requests.post(upload, params={"name": object_name, "uploadType": "media", "ifGenerationMatch": "0"},
                                     headers=dict(auth, **{"Content-Type": "application/octet-stream"}), data=f, timeout=300)
        if response.status_code != 412:
            response.raise_for_status()
        metadata = requests.get(endpoint, headers=auth, timeout=60)
    metadata.raise_for_status()
    meta = metadata.json()
    generation = meta["generation"]
    if meta["bucket"] != BUCKET or meta["name"] != object_name or int(meta["size"]) != size or not generation.isdecimal():
        raise ValueError("GCS metadata mismatch: " + name)
    if meta.get("md5Hash") and base64.b64decode(meta["md5Hash"]).hex() != md5:
        raise ValueError("GCS MD5 mismatch: " + name)
    with requests.get(endpoint, params={"alt": "media", "generation": generation}, headers=auth,
                      stream=True, timeout=300) as response:
        response.raise_for_status()
        if fingerprints(response.iter_content(4 * 1024 ** 2)) != (size, sha, md5):
            raise ValueError("Complete generation-pinned readback mismatch: " + name)
    uri = "gs://" + BUCKET + "/" + object_name
    return {"relative": name, "uri": uri, "generation": generation, "bytes": size, "sha256": sha, "md5": md5,
            "gcs_crc32c": meta["crc32c"], "full_generation_readback_verified": True, **provenance,
            "restore": "gcloud storage cp '" + uri + "#" + generation + "' '" + name + "'"}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--group", choices=["releases", "reads", "genome"], required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        p.error("Choose a fresh receipt path")
    items = members(args.group)
    if args.group == "releases":
        verify_release_members(args.work, items)
    with ThreadPoolExecutor(3) as pool:
        records = list(pool.map(lambda item: mirror(args.work.resolve(), item), items))
    report = {"group": args.group, "verified_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "objects": records}
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
