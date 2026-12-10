"""Fetch one complete public WT ribosome-profiling sequencing run with ENA size and MD5 validation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess

RUN = "SRR28617935"
URL = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR286/035/{RUN}/{RUN}.fastq.gz"
BYTES = 874729809
MD5 = "9163a3dff9fbd37b6193e450e06edccb"

def fetch(folder, threads):
    folder.mkdir(parents=True, exist_ok=True)
    part_dir = folder / "ranges"
    part_dir.mkdir(exist_ok=True)
    chunk = 8 * 1024 * 1024
    def get(start):
        end = min(start + chunk, BYTES) - 1
        target = part_dir / str(start)
        header = part_dir / (str(start) + ".header")
        if not (target.exists() and target.stat().st_size == end-start+1):
            subprocess.run(["curl", "-fsSL", "--retry", "10", "--retry-delay", "2", "--retry-all-errors", "--max-time", "180",
                            "--range", f"{start}-{end}", "--dump-header", str(header), "--output", str(target), URL],
                           check=True)
        assert target.stat().st_size == end-start+1
        assert f"content-range: bytes {start}-{end}/{BYTES}" in header.read_text().lower()
        return target
    with ThreadPoolExecutor(threads) as pool:
        parts = list(pool.map(get, range(0, BYTES, chunk)))
    dest = folder / (RUN + ".fastq.gz")
    md5 = hashlib.md5()
    with dest.open("wb") as out:
        for part in parts:
            buf = part.read_bytes()
            out.write(buf)
            md5.update(buf)
    assert dest.stat().st_size == BYTES and md5.hexdigest() == MD5
    print(RUN, BYTES, MD5, flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    fetch(args.folder,args.threads)
