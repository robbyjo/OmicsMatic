"""Stream the released Pan-UKB or Neale MCHC scan; retain genome-wide significant rows."""
import argparse
import gzip
import hashlib
import json
import math
import urllib.request
from pathlib import Path

PAN = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-30060-both_sexes-irnt.tsv.bgz"
NEALE = "https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/30060_irnt.gwas.imputed_v3.both_sexes.tsv.bgz"
POPULATIONS = ("EAS", "AFR", "AMR", "EUR")
THRESHOLD = 5e-8

class VerifiedStream:
    def __init__(self, source):
        self.source = source
        self.sha = hashlib.sha256()
        self.size = 0

    def read(self, size):
        data = self.source.read(size)
        self.sha.update(data)
        self.size += len(data)
        return data

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", choices=["pan", "neale"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    url = PAN if args.release == "pan" else NEALE
    hits = args.out / "hits.tsv"
    seen = retained = source_nan = 0
    pop_hits = {}
    with urllib.request.urlopen(url, timeout=120) as source, hits.open("xb") as dest:
        upstream_size = int(source.headers["Content-Length"])
        tag = source.headers["ETag"]
        stream = VerifiedStream(source)
        with gzip.GzipFile(fileobj=stream) as scan:
            header = scan.readline()
            dest.write(header)
            cols = header.rstrip().decode().split("\t")
            if args.release == "pan":
                indexes = [cols.index("neglog10_pval_"+p) for p in POPULATIONS]
                cutoff = -math.log10(THRESHOLD)
            else:
                indexes = [cols.index("pval")]
            for line in scan:
                seen += 1
                row = line.rstrip(b"\r\n").split(b"\t")
                passed = False
                for j, index in enumerate(indexes):
                    txt = row[index]
                    if txt == b"NaN":
                        source_nan += 1
                        continue
                    if txt in (b"NA", b""): continue
                    value = float(txt)
                    if not math.isfinite(value) or value < 0 or (args.release == "neale" and value > 1):
                        raise ValueError(f"Invalid source p-value at row {seen}")
                    if (value > cutoff if args.release == "pan" else value < THRESHOLD):
                        passed = True
                        key = POPULATIONS[j] if args.release == "pan" else "EUR"
                        pop_hits[key] = pop_hits.get(key, 0) + 1
                if passed:
                    retained += 1
                    dest.write(line)
    if stream.size != upstream_size or not retained:
        raise ValueError("Incomplete GWAS scan or no significant rows")
    with hits.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    record = dict(url=url, etag=tag, bytes=stream.size, sha256=stream.sha.hexdigest(),
                  rows=seen, significant_union_rows=retained, ancestry_hit_counts=pop_hits,
                  threshold=THRESHOLD, hits_sha256=digest)
    if source_nan:
        record["source_nan_values"] = source_nan
    (args.out / "source.json").write_text(json.dumps(record, indent=2)+"\n")

if __name__ == "__main__":
    main()
