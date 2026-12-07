"""Check whether the smaller deposited P180 genotype files include mitochondrial variants."""
import concurrent.futures
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

ENDPOINT = "https://api.figshare.com/v2/articles/27277578/versions/1"


class DigestReader:
    def __init__(self, stream):
        self.stream = stream
        self.md5 = hashlib.md5()
        self.sha = hashlib.sha256()
        self.n = 0

    def read(self, n=-1):
        block = self.stream.read(n)
        self.md5.update(block)
        self.sha.update(block)
        self.n += len(block)
        return block


def scan(item):
    with urllib.request.urlopen(item["download_url"],timeout=150) as request:
        source=DigestReader(request)
        contigs=Counter()
        if item["name"].endswith(".vcf.gz"):
            with gzip.GzipFile(fileobj=source) as genome:
                for line in genome:
                    if not line.startswith(b"#"):
                        contigs[line.split(b"\t",1)[0].decode("ascii")]+=1
        else:
            # The BIM file identifies every locus of the BED matrix, in the same order.
            from io import BytesIO
            for line in BytesIO(source.read()):
                contigs[line.split(None,1)[0].decode("ascii")]+=1
        if source.n!=item["size"] or source.md5.hexdigest()!=item["computed_md5"]:
            raise ValueError("Figshare source verification failed for " + item["name"])
    return dict(name=item["name"],size=source.n,md5=source.md5.hexdigest(),sha256=source.sha.hexdigest(),
                source_url=item["download_url"],loci_by_contig=dict(sorted(contigs.items())),
                mitochondrial_loci=sum(n for k,n in contigs.items() if k.upper() in ("M","MT","CHRM","CHRMT","26")))


def run():
    files=json.load(urllib.request.urlopen(ENDPOINT,timeout=60))["files"]
    chosen=[f for f in files if f["name"].endswith((".vcf.gz",".bim"))]
    if len(chosen)!=3: raise ValueError("Unexpected Figshare VCF/BIM inventory")
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        return dict(deposit=ENDPOINT, method="Complete decompressed VCF and BIM coordinate scans",
                    files=list(pool.map(scan,chosen)))


if __name__=="__main__":
    dest=Path(sys.argv[1])
    dest.write_bytes((json.dumps(run(),indent=2)+"\n").encode())
