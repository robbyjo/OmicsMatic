"""Preserve the public chromosome tables used by GenomeInfoDb to convert sequence names."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def checksum(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def collect(trace, directory, prefix):
    observed = [line.removeprefix("fetch ") for line in trace.read_text().splitlines() if line.startswith("fetch ")]
    ncbi = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
    expected = ["https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/chromInfo.txt.gz"]
    for release in ("GCF_000001405.40_GRCh38.p14", "GCF_000001405.39_GRCh38.p13"):
        expected.append(ncbi + release + "/" + release + "_assembly_report.txt")
    if observed != expected:
        raise ValueError("The pinned vignette requested different public references. Review its download trace.")
    directory.mkdir()
    refs = []
    for url in expected:
        path = directory / url.split("/")[-1]
        subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "3",
                        "--output", str(path), url], check=True)
        with path.open("rb") as stream:
            sha = checksum(stream)
        uri = prefix.rstrip("/") + "/" + path.name
        uploaded = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        meta = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"]))
        gen = str(meta["generation"])
        with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + gen], stdout=subprocess.PIPE) as readback:
            remote_sha = checksum(readback.stdout)
            readback.stdout.close()
            if readback.wait() or sha != remote_sha or int(meta["size"]) != path.stat().st_size:
                raise ValueError("Reference readback differs for " + path.name + ": " + uploaded.stdout)
        refs.append(dict(file=path.name, source=url, uri=uri, generation=gen, bytes=path.stat().st_size,
                         crc32c=meta["crc32c_hash"], sha256=sha, complete_readback=True,
                         restore=f'gcloud storage cp "{uri}#{gen}" "{path.name}"'))
    (directory / "WORKFLOW-COORDINATE-REFERENCES.json").write_text(json.dumps(
        dict(role="Public chromosome name and assembly metadata requested in the historical vignette", references=refs),
        indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gcs-prefix", required=True)
    args = p.parse_args()
    collect(args.trace, args.out, args.gcs_prefix)
