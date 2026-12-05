"""Check public article input/output availability for P008 and P032 and count the published P032 donor-status rows."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import urlopen

P008 = "https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-15475"
SDRF = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/475/E-MTAB-15475/Files/E-MTAB-15475.sdrf.txt"
P008_COMMIT = "6bf543f82433b792940b17acbe06b6acccdcf187"
P008_REPO = "ventolab/Human-ReproductiveTract-Development-Atlas"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
P032 = "GSE278572"


def fetch(url):
    with urlopen(url, timeout=90) as stream:
        return stream.read()


def p008():
    raw = fetch(SDRF)
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t"))
    url = f"https://api.github.com/repos/{P008_REPO}/git/trees/{P008_COMMIT}?recursive=1"
    tree = json.loads(fetch(url))
    if tree.get("truncated"):
        raise ValueError("Incomplete author code tree")
    paths = [v["path"] for v in tree["tree"] if v["type"] == "blob"]
    releases = {r["Derived Array Data File"] for r in rows if r["Derived Array Data File"]}
    return {"series": "E-MTAB-15475", "series_url": P008, "sdrf": SDRF, "sdrf_sha256": hashlib.sha256(raw).hexdigest(),
            "sdrf_rows": len(rows), "ENA_runs": len({r["Comment[ENA_RUN]"] for r in rows if r["Comment[ENA_RUN]"]}),
            "FASTQ_URIs": len({r["Comment[FASTQ_URI]"] for r in rows if r["Comment[FASTQ_URI]"]}),
            "processed_files": len(releases), "all_processed_filenames_are_STARsolo_archives": all(r.endswith(".starsolo.tar.gz") for r in releases),
            "author_tree_url": url, "author_commit": P008_COMMIT,
            "explicit_souporcell_or_VCF_filenames_in_released_code_tree": [
                p for p in paths if re.search(r"souporcell|[.]vcf(?:[.]gz)?$|(?:^|/)(?:alt|ref)[.]mtx(?:[.]gz)?$",p,re.I)],
            "scope": "Public per-library sequencing is released. The direct run directories and donor genotype output are not identified in these source listings."}


def p032(table):
    url = GEO + P032 + "&targ=self&form=text&view=full"
    series = fetch(url).decode()
    data_files = re.findall(r"^!Series_supplementary_file = (.+)$", series, re.M)
    with table.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        local_pairs, barcodes, wells, donors = set(), set(), set(), set()
        cross = Counter()
        for row in reader:
            pair = (row["well"], row["barcode"])
            if pair in local_pairs:
                raise ValueError("Repeated (well, barcode) pair in original")
            local_pairs.add(pair)
            barcodes.add(row["barcode"])
            wells.add(row["well"])
            donors.add(row["Donor"])
            cross[(row["status"], row["Donor"])] += 1
        fields = reader.fieldnames
    assert donors == {"A", "B", "NA"}
    return {"series": P032, "series_url": url, "public_processed_filenames": [f.rsplit("/",1)[-1] for f in data_files],
            "sample_records": len(re.findall(r"^!Series_sample_id = GSM[0-9]+", series, re.M)),
            "table_fields": fields, "rows": len(local_pairs), "wells": len(wells), "distinct_bare_barcodes": len(barcodes),
            "named_donor_labels": sorted(donors - {"NA"}), "missing_donor_label": "NA",
            "published_status_by_named_or_missing_donor": {s: {d: cross[s,d] for d in sorted(donors)}
                       for s in sorted({status for status, _ in cross})}}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("author_csv", type=Path)
    p.add_argument("summary",type=Path)
    a=p.parse_args()
    a.summary.write_text(json.dumps({"P008":p008(),"P032":p032(a.author_csv)},indent=2)+"\n",encoding="utf-8")
