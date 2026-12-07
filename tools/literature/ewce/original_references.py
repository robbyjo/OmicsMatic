"""Verify the original EWCE 1.16.0 gene sets, length/GC data and orthogene gene-ID dictionary snapshots."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

ARCHIVES = {
    "all_genes-10090-homologene.csv.gz": [
        "4ebaf522fbae7e70813d27bb05886c5ad7f4584aa3569d3a62fc934974d4fac2",
        "https://www.ncbi.nlm.nih.gov/homologene"
    ],
    "all_genes-9606-homologene.csv.gz": [
        "1757d730a852b203bdadc37fc604c82cb8e7a12c2ea9dc6d15409200877098c1",
        "https://www.ncbi.nlm.nih.gov/homologene"
    ],
    "all_genes-hsapiens-gprofiler.csv.gz": [
        "0e31b381ac9bbc93681538b2e20999cd3f689828eb09b1384a271e1f2afa6fc2",
        "https://biit.cs.ut.ee/gprofiler/"
    ],
    "example_genelist.rda": [
        "f229a841667b331e37a4836835a9cbb7a27eff208674eac0c67c9a9c18142654",
        "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/ewceData/example_genelist.rda"
    ],
    "schiz_genes.rda": [
        "a659594f81785caa091e22b0de9b19e25cd946e15c52438da847b9dc1cf5c4a7",
        "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/ewceData/schiz_genes.rda"
    ],
    "ensembl_transcript_lengths_GCcontent.rda": [
        "e3233f2d139400cda99b1b1a48152f6d426d966341417f0ebbfe4d4230ee4343",
        "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/ewceData/ensembl_transcript_lengths_GCcontent.rda"
    ]
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/ewce/original-v1/"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = {}
    for name, (expected, url) in ARCHIVES.items():
        path = args.inputs / name
        if sha(path) != expected:
            raise ValueError("Input checksum differs: " + name)
        uri = PREFIX + name
        upload = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                                text=True, capture_output=True)
        if upload.returncode and not any(k in upload.stderr for k in ("412", "conditionNotMet", "precondition")):
            raise RuntimeError(upload.stderr)
        raw = subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"])
        info = json.loads(raw)
        gen = str(info["generation"])
        crc = info.get("crc32c_hash", info.get("crc32c"))
        md5 = base64.b64encode(hashlib.md5(path.read_bytes()).digest()).decode()
        if str(info["size"]) != str(path.stat().st_size) or info.get("md5_hash", info.get("md5Hash")) != md5 or not crc:
            raise ValueError("GCS metadata mismatch: " + name)
        with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + gen], stdout=subprocess.PIPE) as cp:
            got = hashlib.file_digest(cp.stdout, "sha256").hexdigest()
            if cp.wait() != 0 or got != expected:
                raise ValueError("Generation payload checksum mismatch: " + name)
        rows[name] = dict(source=url, uri=uri, generation=gen, bytes=path.stat().st_size, sha256=expected,
                          md5_base64=md5, crc32c=crc, full_generation_readback_verified=True,
                          restore=["gcloud", "storage", "cp", uri+"#"+gen, name])
    r = dict(status="PASS", files=rows, bytes=sum(x["bytes"] for x in rows.values()))
    with args.out.open("x") as f:
        json.dump(r, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
