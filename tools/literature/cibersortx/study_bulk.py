"""Restore the 14 published P046 4DN gene-expression objects using their public DRS URLs."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np


PORTAL = "https://data.4dnucleome.org"
QUERY = PORTAL + "/search/?" + urllib.parse.urlencode({
    "type": "ExperimentSetReplicate", "dataset_label": "RNA-seq on fetal cortical glial cells",
    "limit": "all", "format": "json"})


def get_json(url):
    with urllib.request.urlopen(url, timeout=120) as response:
        return json.load(response)


def fetch(source, directory):
    acc, group, expected = source
    drs = PORTAL + "/ga4gh/drs/v1/objects/" + acc
    record = get_json(drs)
    url, = (m["access_url"]["url"] for m in record["access_methods"] if m["type"] == "https")
    if urllib.parse.urlsplit(url).netloc != "4dn-open-data-public.s3.amazonaws.com":
        raise ValueError("DRS did not explicitly publish an anonymous 4DN Open Data URL")
    md5, = (h["checksum"] for h in record["checksums"] if h["type"] == "md5")
    assert md5 == expected
    path = directory / (acc + ".tsv")
    if not path.exists():
        with urllib.request.urlopen(url, timeout=180) as response, path.open("xb") as fp:
            shutil.copyfileobj(response, fp)
    data = path.read_bytes()
    if len(data) != record["size"] or hashlib.md5(data).hexdigest() != md5:
        raise ValueError(f"Complete original checksum or size differs for {acc}")
    return dict(accession=acc, group=group, name=path.name, bytes=len(data), md5=md5,
                sha256=hashlib.sha256(data).hexdigest(), source_url=url, public_drs_url=drs)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("original_directory", type=Path)
    ap.add_argument("private_output", type=Path)
    ap.add_argument("--rscript", help="Optional Rscript with installed tximport")
    args = ap.parse_args()
    args.original_directory.mkdir(parents=True, exist_ok=True)
    args.private_output.mkdir(parents=True, exist_ok=False)
    sources = []
    for item in get_json(QUERY)["@graph"]:
        expr, = (f for e in item["experiments_in_set"] for f in e["processed_files"]
                 if f["file_type"] == "gene expression" and f["status"] == "released")
        group = item["condition"].split()[-1]
        sources.append((expr["accession"], group, expr["md5sum"]))
    assert len(sources) == len(set(a for a, _, _ in sources)) == 14
    with ThreadPoolExecutor(max_workers=4) as pool:
        files = list(pool.map(lambda s: fetch(s, args.original_directory), sorted(sources)))
    out = args.private_output
    (out / "original-sources.json").write_text(json.dumps(files, indent=2) + "\n")
    genes, counts, abundance = [], [], []
    for entry in files:
        with (args.original_directory / entry["name"]).open() as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            values = [(r["gene_id"], float(r["expected_count"]), float(r["TPM"])) for r in rows]
        ids, read, tpm = map(list, zip(*values))
        if not genes:
            genes = ids
        assert genes == ids and len(set(ids)) == len(ids)
        counts.append(read)
        abundance.append(tpm)
    result = dict(files=len(files), genes=len(genes), cells_per_matrix=len(genes)*len(files),
                  original_bytes=sum(f["bytes"] for f in files), all_official_drs_md5_match=True)
    count_path = out / "counts.tsv"
    for name, values in ((count_path, counts), (out / "TPM.tsv", abundance)):
        with name.open("w", newline="") as handle:
            w = csv.writer(handle, delimiter="\t", lineterminator="\n")
            w.writerow(["gene", *(f["accession"] for f in files)])
            w.writerows((g, *r) for g, r in zip(genes, zip(*values)))
    if args.rscript:
        expression = '''
        a <- commandArgs(TRUE)
        files <- a[-(1:2)]
        tx <- tximport::tximport(files,type="rsem",txIn=FALSE,txOut=FALSE,
                                countsFromAbundance="no",importer=read.delim)
        ct <- read.delim(a[1],check.names=FALSE,row.names=1)
        ab <- read.delim(a[2],check.names=FALSE,row.names=1)
        stopifnot(identical(rownames(ct),rownames(tx$counts)),
                  identical(rownames(ab),rownames(tx$abundance)),
                  all(as.matrix(ct)==tx$counts),all(as.matrix(ab)==tx$abundance))
        cat(as.character(packageVersion("tximport")))
        '''
        run = subprocess.run([args.rscript, "--vanilla", "-e", expression, str(count_path),
                              str(out / "TPM.tsv"),
                              *(str(args.original_directory / f["name"]) for f in files)],
                             check=True, text=True, capture_output=True)
        result.update(tximport_version=run.stdout.strip(), all_tximport_counts_and_tpm_exact=True)
    result["libraries_per_released_group"] = {
        g: sum(f["group"] == g for f in files) for g in sorted({f["group"] for f in files})}
    result["tpm_library_sum_range"] = [float(f(np.array(abundance).sum(axis=1))) for f in (min, max)]
    (out / "aggregate.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
