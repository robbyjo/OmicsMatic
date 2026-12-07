"""Inspect the deposited P131 factor GWAS and prepare regional public data for MiXeR.

Keep the two source data releases distinct. The original N estimator precedes even
warning removal, so an estimate from the released with-QSNP file is an approximation.
"""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import urllib.request


def download(record, destination):
    if not destination.exists():
        partial = destination.with_name(destination.name + ".part")
        request = urllib.request.Request(record["download_url"], headers={"User-Agent": "OmicsMatic research"})
        with urllib.request.urlopen(request, timeout=180) as response, partial.open("wb") as out:
            shutil.copyfileobj(response, out, 4 * 1024 * 1024)
        partial.replace(destination)
    with destination.open("rb") as raw:
        md5 = hashlib.file_digest(raw, "md5").hexdigest()
    if md5 != record["computed_md5"] or destination.stat().st_size != record["size"]:
        raise ValueError(f"Figshare size/MD5 mismatch for {destination.name}")
    with destination.open("rb") as raw:
        sha = hashlib.file_digest(raw, "sha256").hexdigest()
    return {"name": record["name"], "bytes": record["size"], "md5": md5,
            "sha256": sha, "url": record["download_url"]}


def read_stats(path, regional_out):
    histogram = collections.Counter()
    sums = []
    chunk = []
    eligible = 0
    with gzip.open(path, "rt", newline="") as src:
        header = src.readline().rstrip().split()
        if header != "CHR BP A1 A2 beta SE MAF P SNP Z".split():
            raise ValueError(f"Unexpected columns {header!r}")
        if regional_out is not None:
            regional_out.write("\t".join(header) + "\n")
        for line in src:
            chrom, pos, a1, a2, beta, se, freq, pval, snp, zscore = line.split()
            histogram[chrom] += 1
            if regional_out is not None and chrom in ("21", "22"):
                regional_out.write("\t".join([chrom, pos, a1, a2, beta, se, freq, pval, snp, zscore]) + "\n")
            if freq == "NA" or se == "NA":
                continue
            maf, serr = float(freq), float(se)
            if 0.1 <= maf <= 0.4:
                if not math.isfinite(serr) or serr == 0:
                    raise ValueError("Undefined effective N")
                chunk.append(1.0 / (2.0 * maf * (1.0 - maf) * serr**2))
                eligible += 1
                if len(chunk) == 4096:
                    sums.append(math.fsum(chunk))
                    chunk.clear()
    return {"variants": sum(histogram.values()), "variants_by_chromosome": dict(histogram),
            "n_estimator_variants": eligible, "n_estimate": math.fsum(sums + [math.fsum(chunk)]) / eligible}


def factor(files, prefix, root):
    filt = files[prefix + ".tsv.gz"]
    unfiltered = files[prefix + "_withQSNP.tsv.gz"]
    results = {}
    regional_path = root / (prefix + ".region.tsv.gz")
    for label, record in (("with_qsnp", unfiltered), ("published", filt)):
        source = root / record["name"]
        print(f"Retrieving {record['name']}", flush=True)
        results[label] = download(record, source)
        print(f"Verified {record['name']}", flush=True)
        if label == "published":
            with gzip.open(regional_path, "wt") as out:
                summary = read_stats(source, out)
        else:
            summary = read_stats(source, None)
        results[label].update(summary)
    estimate = results["with_qsnp"]["n_estimate"]
    destination = root / (prefix + ".mixer.tsv.gz")
    with gzip.open(regional_path, "rt") as raw, gzip.open(destination, "wt") as out:
        out.write("CHR\tBP\tSNP\tA1\tA2\tZ\tN\tP\n")
        for row in csv.DictReader(raw, delimiter="\t"):
            out.write("\t".join([row[k] for k in ("CHR", "BP", "SNP", "A1", "A2", "Z")]
                                + [format(estimate, ".17g"), row["P"]]) + "\n")
    results["regional_input"] = {"name": destination.name, "chromosomes": [21, 22],
                                 "N": estimate, "n_source": "with_qsnp estimate"}
    with destination.open("rb") as raw:
        results["regional_input"]["sha256"] = hashlib.file_digest(raw, "sha256").hexdigest()
    (root / (prefix + ".json")).write_text(json.dumps(results, indent=2) + "\n")
    print(f"Finished {prefix}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figshare-record", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    args.out.mkdir(mode=0o700, parents=True, exist_ok=True)
    records = {item["name"]: item for item in json.loads(args.figshare_record.read_text())["files"]}
    prefixes = ["MDD_" + item + "_Factor" for item in ("CVD", "Gastro", "Immune", "Metab")]
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(lambda prefix: factor(records, prefix, args.out), prefixes))
