"""Acquire the complete NA12878 chromosome 20 alignment containers from the IGSR GRCh38 exome CRAM."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/data/"
       "CEU/NA12878/exome_alignment/NA12878.alt_bwamem_GRCh38DH.20150826.CEU.exome.cram")


def get_range(begin, end, size=None):
    request = urllib.request.Request(URL, headers={"Range": f"bytes={begin}-{end-1}"})
    with urllib.request.urlopen(request, timeout=150) as stream:
        bounds, raw_total = stream.headers["Content-Range"].split("/")
        total = int(raw_total)
        if stream.status != 206 or bounds != f"bytes {begin}-{end-1}" or (size is not None and total != size):
            raise ValueError("Public server did not return the requested CRAM bytes")
        data = stream.read()
    if len(data) != end-begin:
        raise ValueError("Truncated CRAM range")
    return data, total


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--index", type=Path, required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    with gzip.open(args.index, "rt") as src:
        slices = [list(map(int, row.split())) for row in src]
    header_end = min(x[3] for x in slices)
    header, size = get_range(0, header_end)
    header_file = args.out/"header.cram"
    header_file.write_bytes(header)
    sam = subprocess.check_output(["samtools", "view", "-H", str(header_file)], text=True)
    contigs = [line.split("\t")[1][3:] for line in sam.splitlines() if line.startswith("@SQ\t")]
    ref = contigs.index("chr20")
    selected = [s for s in slices if s[0] == ref]
    low = min(s[3] for s in selected)
    high = min(s[3] for s in slices if s[3] > max(x[3] for x in selected))
    if any(s[0] != ref for s in slices if low <= s[3] < high):
        raise ValueError("Mixed-reference CRAM container span")
    spans = [(i, min(i+8*1024**2, high)) for i in range(low, high, 8*1024**2)]
    cram = args.out/"NA12878.chr20.cram"
    with cram.open("xb") as out, concurrent.futures.ThreadPoolExecutor(4) as pool:
        out.write(header)
        for chunk, _ in pool.map(lambda b: get_range(*b, size), spans):
            out.write(chunk)
        # Preserve the original 38-byte CRAM 3 EOF container; samtools quickcheck verifies it.
        eof, _ = get_range(size-38, size, size)
        out.write(eof)
    subprocess.run(["samtools","quickcheck","-v",str(cram)],check=True)
    bam=args.out/"NA12878.chr20.bam"
    subprocess.run(["samtools","view","-@","2","-T",str(args.fasta),"-b","-o",str(bam),str(cram)],check=True)
    subprocess.run(["samtools","index","-@","2",str(bam)],check=True)
    idstats = subprocess.check_output(["samtools","idxstats",str(bam)],text=True)
    rows = [r.split("\t") for r in idstats.splitlines()]
    if sum(int(r[2]) for r in rows if r[0] != "chr20") != 0:
        raise ValueError("Unexpected mapped chromosome")
    mapped = sum(int(r[2]) for r in rows)
    unmapped = sum(int(r[3]) for r in rows)
    if not mapped: raise ValueError("Empty chromosome")
    record = dict(source=URL,source_bytes=size,source_index_sha256=hashlib.sha256(args.index.read_bytes()).hexdigest(),
                  chromosome="chr20",header_bytes=header_end,first_container_offset=low,next_reference_offset=high,
                  source_container_span_bytes=high-low,source_slices=len(selected),mapped_alignment_records=mapped,
                  unmapped_alignment_records=unmapped)
    (args.out/"acquisition.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__ == "__main__":
    main()
