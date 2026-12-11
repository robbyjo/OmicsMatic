"""Fetch unchanged leading bytes of the four publicly submitted P011 BAMs, with exact HTTP range checks."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

EXPECTED = {"SRR39951680", "SRR39951681", "SRR39951682", "SRR39951683"}


def fetch(row, directory, size):
    run = row["run_accession"]
    submitted = row["submitted_ftp"]
    count = int(row["submitted_bytes"])
    if not submitted.startswith("ftp.sra.ebi.ac.uk/") or size >= count:
        raise ValueError(f"{run} has no suitable public submitted BAM for this byte range")
    url = "https://" + submitted
    if not url.endswith(".bam"):
        raise ValueError("Expected a submitted BAM")
    file = directory / (run + ".prefix.bam")
    partial = directory / (run + ".partial")
    if file.exists() or partial.exists():
        raise FileExistsError("Use a new output directory")
    for attempt in range(8):
        request = urllib.request.Request(url, headers={"Range": f"bytes=0-{size-1}",
            "Accept-Encoding":"identity", "User-Agent":"OmicsMatic-public-study-audit/1.0"})
        try:
            with urllib.request.urlopen(request, timeout=45) as response:
                interval = response.headers.get("Content-Range", "")
                if response.status != 206 or interval != f"bytes 0-{size-1}/{count}":
                    raise ValueError(f"{run} returned {response.status} with unexpected Content-Range {interval}")
                blob = response.read(size+1)
                if len(blob) != size or not blob.startswith(b"\x1f\x8b"):
                    raise OSError("Incomplete or unexpected compressed BAM prefix")
                etag = response.headers.get("ETag")
            with partial.open("xb") as output:
                output.write(blob)
            partial.rename(file)
            return {"run":run,"basename":file.name,"source_url":url,"bytes":size,"source_bytes":count,
                    "source_md5_from_ena":row["submitted_md5"],"content_range":interval,
                    "server_etag":etag,"sha256":hashlib.sha256(blob).hexdigest()}
        except (OSError, urllib.error.URLError):
            if partial.exists():
                partial.unlink()
            if attempt == 7:
                raise
            time.sleep(min(1+attempt,5))


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ena",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--bytes",type=int,default=4*1024*1024)
    args=ap.parse_args()
    if args.bytes<65536:
        ap.error("--bytes must be at least one maximum-size BGZF block")
    with args.ena.open(encoding="utf8",newline="") as stream:
        records=list(csv.DictReader(stream,delimiter="\t"))
    if len(records)!=4 or {r["run_accession"] for r in records}!=EXPECTED:
        ap.error("Expected the four P011 ENA submitted runs")
    args.out.mkdir(parents=True,exist_ok=False)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(lambda r:fetch(r,args.out,args.bytes),records))
    report={"status":"PASS","study":"PRJNA1505691","ranges":sorted(results,key=lambda r:r["run"]),
            "scope":"Leading original compressed bytes only. The complete-file MD5 values are repository declarations."}
    (args.out/"BAM-RANGES.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
