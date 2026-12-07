"""Fetch complete mtDNA-only BAMs for P180's two fully public SGDP comparators using HTTP ranges."""
import argparse
import csv
import hashlib
import http.client
import io
import json
from pathlib import Path
import ssl
import tarfile
from urllib.parse import urlsplit
from urllib.request import urlopen

BASE = "https://sharehost.hms.harvard.edu/genetics/reich_lab/sgdp/"
METADATA = BASE + "SGDP_metadata.279public.21signedLetter.44Fan.samples.txt"
INDEX = BASE + "ena.ftp.pointers.txt"
COVERAGE = BASE + "MT-bams/MT.publicSamples.coverage.txt"
ARCHIVE = BASE + "MT-bams/MT.bams.tar"


def get(url):
    with urlopen(url, timeout=60) as stream:
        return stream.read()


def run(root):
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    metadata, index, cov = map(get, (METADATA, INDEX, COVERAGE))
    records = list(csv.DictReader(io.StringIO(metadata.decode("utf8", "replace")), delimiter="\t"))
    consent = next(c for c in records[0] if "X=FullyPublic" in c)
    chosen = [r for r in records if r["Population_ID"] == "Armenian"]
    assert len(chosen) == 2 and all(r[consent] == "X" for r in chosen)
    ids = {r["Illumina_ID"] + ".MT.bam": r for r in chosen}
    assert all(r["SGDP_ID"].encode() in index and (r["Illumina_ID"] + ".MT").encode() in cov for r in chosen)
    url = urlsplit(ARCHIVE)
    conn = http.client.HTTPSConnection(url.hostname, timeout=80, context=ssl.create_default_context())
    total_size = None
    downloaded = 0
    def part(start, n):
        nonlocal total_size, downloaded
        for retry in range(3):
            try:
                conn.request("GET", url.path, headers={"Range": f"bytes={start}-{start+n-1}"})
                resp = conn.getresponse()
                rng, size = resp.getheader("Content-Range","").split("/")
                assert resp.status == 206 and rng == f"bytes {start}-{start+n-1}"
                if total_size is None:
                    total_size = int(size)
                assert int(size) == total_size
                chunk = resp.read()
                assert len(chunk) == n
                downloaded += n
                return chunk
            except (OSError,http.client.HTTPException):
                conn.close()
                if retry == 2:
                    raise
    pos = 0
    member_log = []
    headers = 0
    while len(member_log) < len(chosen):
        hdr = part(pos, 512)
        headers += 1
        info = tarfile.TarInfo.frombuf(hdr, "ascii", "strict")
        if info.name in ids:
            row = ids[info.name]
            target = root / info.name
            h = hashlib.sha256()
            # An individual member is small enough for ordinary filesystem use.
            assert 0 < info.size < 1024**3 and info.isreg()
            with target.open("xb") as out:
                for i in range(0, info.size, 8*1024**2):
                    chunk = part(pos+512+i, min(8*1024**2, info.size-i))
                    out.write(chunk)
                    h.update(chunk)
            member_log.append(dict(filename=info.name, start=pos+512, bytes=info.size, sha256=h.hexdigest(),
                                   sample=row["SGDP_ID"], consent="X", reported_coverage=next(float(x.split()[1])
                                   for x in cov.decode().splitlines() if x.startswith(row["Illumina_ID"]+".MT\t"))))
        pos += 512 + (info.size+511)//512*512
        assert pos <= total_size
    conn.close()
    evidence=dict(source=ARCHIVE,metadata=METADATA,metadata_sha256=hashlib.sha256(metadata).hexdigest(),
                  ena_pointer_source=INDEX,ena_pointer_sha256=hashlib.sha256(index).hexdigest(),
                  coverage_source=COVERAGE,coverage_sha256=hashlib.sha256(cov).hexdigest(),archive_bytes=total_size,
                  bytes_read=downloaded,tar_header_count=headers,members=member_log)
    (root/"acquisition.json").write_text(json.dumps(evidence,indent=2)+"\n")

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--private-root",required=True,type=Path)
    run(p.parse_args().private_root)
