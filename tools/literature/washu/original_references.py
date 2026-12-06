"""Preserve reusable original sources and released benchmark files at checked object generations."""
import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/washu/54.0.4/"
COMMIT = "97a18543afb410c8b03785a37bd22c88082a45e9"
FILES = {
    "eg-react-54.0.4.tar.gz": ("https://codeload.github.com/lidaof/eg-react/tar.gz/" + COMMIT, "fc895e70f5f4902f4746b8f4f4e7211dfb3fbb6553ab39639cf501d8085b2b26"),
    "node-v16.20.2-linux-x64.tar.xz": ("https://nodejs.org/dist/v16.20.2/node-v16.20.2-linux-x64.tar.xz", "874463523f26ed528634580247f403d200ba17a31adf2de98a7b124c6eb33d87"),
    "test.hic": ("https://raw.githubusercontent.com/aidenlab/straw/82fba9cf7f323a432bad4ac9a33d1ee65de00a47/R/inst/extdata/test.hic", "0ca7413ec9a0e245ba265cff36c5ba951d47d3d60be169e51534c0292d79c5f2"),
    "test_chr22.hic": ("https://raw.githubusercontent.com/igvteam/hic-straw/6cf5848480906f7a6ec32200b550236b5268cd1e/test/data/test_chr22.hic", "32d3f8448f858d0b4bac2bdb56f190d43eb8447aaf47a8d4bacb1029d5c8f499"),
    "GM12878-loops.txt.gz": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_GM12878_primary+replicate_HiCCUPS_looplist.txt.gz", "83e2f0c74dd713b1bbf889d982c6905c138f248147656bf29542db3bad46df97"),
}

def digest(fh):
    h = hashlib.sha256()
    size = 0
    while chunk := fh.read(4 << 20):
        h.update(chunk)
        size += len(chunk)
    return size, h.hexdigest()

def archive(path):
    url, sha = FILES[path.name]
    with path.open("rb") as fh:
        size, actual = digest(fh)
    if actual != sha:
        raise ValueError("Local checksum differs for " + path.name)
    uri = PREFIX + path.name
    command = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
    status = subprocess.run(command, capture_output=True)
    if status.returncode:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=True)
        status = subprocess.run(command, capture_output=True, check=True)
    info = json.loads(status.stdout)
    gen = str(info["generation"])
    if not gen.isdecimal() or int(info["size"]) != size:
        raise ValueError("Invalid public reference generation")
    with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + gen], stdout=subprocess.PIPE) as p:
        readback = digest(p.stdout)
        if p.wait() or readback != (size, sha):
            raise ValueError("Full reference readback differs")
    return {"name":path.name, "source":url, "bytes":size, "sha256":sha, "uri":uri, "generation":gen,
            "gcs_crc32c":info.get("crc32c_hash"), "full_generation_readback_verified":True,
            "restore":["gcloud","storage","cp",uri+"#"+gen,path.name]}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with ThreadPoolExecutor(3) as pool:
        records = list(pool.map(archive, [args.refs / name for name in FILES]))
    with args.out.open("x") as out:
        json.dump({"status":"PASS","source_commit":COMMIT,"objects":records},out,indent=2)
        out.write("\n")
