#!/usr/bin/env python3
"""Rebuild deidentified VEST4 score histograms from public gene-level MyVariant queries."""
import argparse
from collections import Counter
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import re
import time
import requests

API = "https://myvariant.info/v1"
GENES = ("BRCA1", "BRCA2", "MLH1", "MSH2")
FIELDS = "dbnsfp.genename,dbnsfp.ref,dbnsfp.alt,dbnsfp.vest4.score,clinvar.rcv.clinical_significance"
CLASSES = {
    "pathogenic": 1, "likely pathogenic": 1, "pathogenic/likely pathogenic": 1,
    "benign": 0, "likely benign": 0, "benign/likely benign": 0,
}
SNV = re.compile(r"chr[0-9XY]+:g\.[0-9]+([ACGT])>([ACGT])\Z")

def values(item):
    return item if isinstance(item, list) else [item]

def classify(hit, gene):
    entry = hit["dbnsfp"]
    match = SNV.fullmatch(hit["_id"])
    if not match or (entry.get("ref"), entry.get("alt")) != match.groups():
        return "non_snv_or_mismatched_allele", None
    if set(values(entry.get("genename"))) != {gene}:
        return "ambiguous_gene", None
    scores = values(entry["vest4"]["score"])
    finite = [float(x) for x in scores if x not in (None, ".")]
    if not finite:
        return "missing_score", None
    if not all(math.isfinite(x) and 0 <= x <= 1 for x in finite):
        raise ValueError("Invalid score in retrieved source")
    labels = {str(x).strip().lower() for r in values(hit["clinvar"]["rcv"])
              for x in values(r.get("clinical_significance"))}
    if not labels or labels.difference(CLASSES):
        return "other_or_unspecified_rcv", None
    outcomes = {CLASSES[x] for x in labels}
    if len(outcomes) != 1:
        return "discordant_rcv_classes", None
    return "retained", (outcomes.pop(), max(finite))

def fetch(out):
    out.mkdir(exist_ok=False)
    groups = Counter()
    receipt = {"api": API, "fields": FIELDS, "query_totals": {}, "exclusions": {},
               "coordinate_system": "MyVariant default hg19; public gene queries",
               "score": "maximum observed raw dbNSFP VEST4 score across reported isoforms",
               "as_of_utc": dt.datetime.now(dt.timezone.utc).isoformat(), "queries": {}}
    session = requests.Session()
    def get(endpoint, params):
        for attempt in range(4):
            try:
                response = session.get(API + endpoint, params=params, timeout=70)
                response.raise_for_status()
                return response.json()
            except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as exc:
                if attempt == 3 or (isinstance(exc, requests.HTTPError) and response.status_code < 500 and response.status_code != 429):
                    raise
                time.sleep(2 ** attempt)
    meta = get("/metadata", {})
    receipt["myvariant_build"] = meta["build_version"]
    receipt["source_versions"] = {k:meta["src"][k]["version"] for k in ("dbnsfp", "clinvar")}
    for gene in GENES:
        query = f"dbnsfp.genename:{gene} AND _exists_:dbnsfp.vest4.score AND _exists_:clinvar.rcv.clinical_significance"
        receipt["queries"][gene] = query
        page = get("/query", {"q": query, "fields": FIELDS, "fetch_all":"true", "size":1000})
        total = page["total"]
        seen = set()
        counts = Counter()
        while len(seen) < total:
            hits = page.get("hits")
            if not hits:
                raise RuntimeError(f"Incomplete {gene} page")
            for hit in hits:
                if hit["_id"] in seen:
                    raise RuntimeError(f"Repeated {gene} record")
                seen.add(hit["_id"])
                reason, result = classify(hit, gene)
                counts[reason] += 1
                if result is not None:
                    label, score = result
                    groups[(gene, label, score)] += 1
            if len(seen) < total:
                page = get("/query", {"scroll_id":page["_scroll_id"]})
        if len(seen) != total or sum(counts.values()) != total:
            raise RuntimeError(f"Invalid complete query for {gene}")
        receipt["query_totals"][gene] = total
        receipt["exclusions"][gene] = dict(sorted(counts.items()))
    if get("/metadata", {})["build_version"] != receipt["myvariant_build"]:
        raise RuntimeError("Source changed between queries")
    histogram = out / "histogram.tsv"
    with histogram.open("w", newline="") as f:
        t = csv.writer(f, delimiter="\t", lineterminator="\n")
        t.writerow(["gene", "class", "raw_score_max", "allele_count"])
        for (gene, label, score), n in sorted(groups.items()):
            t.writerow([gene, label, score, n])
    receipt["histogram_sha256"] = hashlib.sha256(histogram.read_bytes()).hexdigest()
    (out/"sources.json").write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps(receipt["query_totals"]))

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="new directory under a private academic results location")
    fetch(p.parse_args().out)
