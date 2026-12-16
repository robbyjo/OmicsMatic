"""Extract complete chr1 prefixes from the three released GM12878 ATAC BAMs without requiring an index."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from threading import Thread
from urllib.request import Request, urlopen

ACCESSIONS = ("ENCFF981FXV", "ENCFF962FMH", "ENCFF440GRZ")
LIMIT = 256 * 1024 * 1024


def file_hash(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def extract(entry, output, stop):
    accession = entry["accession"]
    path = output / (accession + ".bam")
    if path.exists():
        raise FileExistsError(path)
    url = entry["cloud_metadata"]["url"]
    guard = output / (accession + ".boundary.tsv")
    expression = ('/^@/ {print; next} $3 != "chr1" || $4 > limit '
                  '{print $3 "\\t" $4 > guard; exit} {print}')
    inflator = subprocess.Popen(["samtools", "view", "--no-PG", "-h", "-"],
                                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    selector = subprocess.Popen(["awk", "-v", "limit=" + str(stop), "-v", "guard=" + str(guard), expression],
                                stdin=inflator.stdout, stdout=subprocess.PIPE)
    inflator.stdout.close()
    writer = subprocess.Popen(["samtools", "view", "--no-PG", "-b", "-o", str(path), "-"], stdin=selector.stdout)
    selector.stdout.close()
    transferred = 0
    checksum = hashlib.sha256()
    with urlopen(Request(url, headers={"Range": f"bytes=0-{LIMIT-1}"}), timeout=90) as response:
        if response.status != 206 or not response.headers.get("Content-Range", "").startswith("bytes 0-"):
            raise ValueError("Source did not honor bounded HTTP range")
        try:
            while data := response.read(262144):
                transferred += len(data)
                checksum.update(data)
                inflator.stdin.write(data)
        except BrokenPipeError:
            pass
        finally:
            try:
                inflator.stdin.close()
            except BrokenPipeError:
                pass
    inflator.wait()
    if selector.wait() or writer.wait() or not guard.is_file():
        raise ValueError(f"Unconfirmed first excluded source record for {accession}")
    chrom, pos = guard.read_text().strip().split("\t")
    if chrom != "chr1" or int(pos) <= stop:
        raise ValueError("The archived region is incomplete")
    subprocess.run(["samtools", "quickcheck", str(path)], check=True)
    subprocess.run(["samtools", "index", str(path)], check=True)
    count = int(subprocess.check_output(["samtools", "view", "-c", str(path)], text=True))
    return {"accession": accession, "source_url": url, "assembly": entry["assembly"],
            "biological_replicates": entry["biological_replicates"], "official_source_bytes": entry["file_size"],
            "official_source_md5": entry["md5sum"], "bounded_download_bytes": transferred,
            "transferred_prefix_sha256": checksum.hexdigest(), "covered_read_starts": [1, stop],
            "first_excluded_alignment": [chrom, int(pos)], "retained_alignments": count,
            "file": path.name, "size": path.stat().st_size, "sha256": file_hash(path)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--stop", type=int, default=25000000)
    args = p.parse_args()
    files = json.loads(args.metadata.read_text())["files"]
    inputs = [next(f for f in files if f["accession"] == a) for a in ACCESSIONS]
    if any(f["file_format"] != "bam" or f["output_type"] != "alignments" or f["assembly"] != "GRCh38" for f in inputs):
        raise ValueError("Unexpected ENCODE resource metadata")
    args.out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(3) as ex:
        records = list(ex.map(lambda f: extract(f, args.out, args.stop), inputs))
    (args.out / "ENCODE-REFERENCE.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
