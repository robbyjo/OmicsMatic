"""Recover the P045 indexed human mitochondrial regions using the existing ENA source receipt."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import subprocess
import time
from urllib.request import Request, urlopen


def recover(record, root):
    run = record["run"]
    folder = root / run
    folder.mkdir(exist_ok=True)
    index = folder / "source.bai"
    url = record["source_bam"]
    if not url.startswith("http://ftp.sra.ebi.ac.uk/vol1/run/") or record["region"] != "MT":
        raise ValueError("Unexpected ENA location or mitochondrial coordinate")
    chunks = []
    total = record["index_bytes"]
    # ENA accepts explicit byte ranges for the BAM indexes even when a request
    # for an entire index is unavailable through the same endpoint.
    for start in range(0, total, 1024 * 1024):
        end = min(start + 1024 * 1024, total) - 1
        req = Request(url + ".bai", headers={"Range": f"bytes={start}-{end}"})
        for attempt in range(5):
            try:
                with urlopen(req, timeout=45) as response:
                    data = response.read()
                    if (response.status != 206 or response.headers.get("Content-Range") !=
                            f"bytes {start}-{end}/{total}" or len(data) != end - start + 1):
                        raise ValueError("Unexpected ENA index range")
                chunks.append(data)
                break
            except (OSError, ValueError, HTTPException):
                if attempt == 4:
                    raise
                time.sleep(2 ** attempt)
    content = b"".join(chunks)
    if len(content) != total or hashlib.md5(content).hexdigest() != record["archive_index_md5"]:
        raise ValueError("ENA BAM index failed the archive digest check")
    index.write_bytes(content)
    region_bam = folder / "MT.bam"
    subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(region_bam),
                    url + "##idx##" + str(index.resolve()), "MT"], check=True)
    subprocess.run(["samtools", "quickcheck", str(region_bam)], check=True)
    subprocess.run(["samtools", "index", str(region_bam)], check=True)
    header = subprocess.check_output(["samtools", "view", "-H", str(region_bam)]).decode()
    if "@SQ\tSN:MT\tLN:16569" not in header or not int(subprocess.check_output(
            ["samtools", "view", "-c", str(region_bam), "MT"])):
        raise ValueError("Missing or incompatible BAM region")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", type=Path, required=True, help="haplogrep2/STUDY-SOURCES.json")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    records = json.loads(args.sources.read_text())["P045"]["inputs"]
    if len(records) != 6 or len({r["run"] for r in records}) != 6:
        raise ValueError("Expected six distinct ENA records")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda row: recover(row, args.out), records))


if __name__ == "__main__":
    main()
