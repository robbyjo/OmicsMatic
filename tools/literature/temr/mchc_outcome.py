"""Recover measured hypertension associations and compare exposure support across releases."""
import argparse
import csv
import gzip
import hashlib
import json
import urllib.request
import zipfile
from pathlib import Path
from mchc_scan import VerifiedStream, POPULATIONS, THRESHOLD

OUTCOME = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-401-both_sexes.tsv.bgz"
BBJ = "https://humandbs.dbcls.jp/files/hum0197/hum0197.v5.finemap.MCHC.v1.zip"

def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("pan_hits","neale_hits","bbj_zip","out"): ap.add_argument(arg,type=Path)
    a = ap.parse_args()
    a.out.mkdir()
    with a.pan_hits.open() as f:
        pan = {":".join(r[k] for k in ("chr","pos","ref","alt")):r for r in csv.DictReader(f,delimiter="\t")}
    with a.neale_hits.open() as f: neale = {r["variant"]:r for r in csv.DictReader(f,delimiter="\t")}
    bbj = {}
    bbj_rows = 0
    with zipfile.ZipFile(a.bbj_zip) as archive, archive.open("BBJ.MCHC.Kanai2021.FINEMAP.tsv.gz") as packed:
        with gzip.open(packed,"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                bbj_rows += 1
                if float(r["pvalue"]) < THRESHOLD or r["variant"] in pan:
                    prev = bbj.setdefault(r["variant"],r)
                    if any(prev[k] != r[k] for k in ("pvalue","beta_marginal","se_marginal")):
                        raise ValueError("Inconsistent BBJ marginal estimates for "+r["variant"])
    bbj_hits = {k for k,r in bbj.items() if float(r["pvalue"]) < THRESHOLD}
    comparison = {"bbj_archive":{"url":BBJ,"sha256":digest(a.bbj_zip),"bytes":a.bbj_zip.stat().st_size},
                  "bbj_finemapped_region_rows":bbj_rows,"bbj_significant_variants":len(bbj_hits),
                  "neale_significant_variants":len(neale),"pan_four_population_union":len(pan),
                  "pan_hit_present_in_bbj_finemapped_regions":len(pan.keys() & bbj.keys()),
                  "pan_hit_significant_in_bbj":len(pan.keys() & bbj_hits),"pan_hit_significant_in_neale":len(pan.keys() & neale.keys()),
                  "hits_shared_by_three_scans":len(pan.keys() & neale.keys() & bbj_hits)}
    outcome_file = a.out/"outcome-hits.tsv"
    source_rows = matched = complete = 0
    with urllib.request.urlopen(OUTCOME,timeout=180) as raw, outcome_file.open("xb") as out:
        size = int(raw.headers["Content-Length"])
        etag = raw.headers["ETag"]
        source = VerifiedStream(raw)
        with gzip.GzipFile(fileobj=source) as scan:
            header = scan.readline(); out.write(header)
            cols = header.decode().rstrip().split("\t")
            if cols[:4] != ["chr","pos","ref","alt"]: raise ValueError("Unexpected allele key")
            flags = [cols.index("low_confidence_"+p) for p in POPULATIONS]
            for line in scan:
                source_rows += 1
                fields = line.rstrip(b"\r\n").split(b"\t",4)
                key = b":".join(fields[:4]).decode()
                if key not in pan: continue
                matched += 1
                out.write(line)
                row = line.rstrip(b"\r\n").split(b"\t")
                complete += all(row[i] == b"false" for i in flags)
    if source.size != size: raise ValueError("Incomplete Pan-UKB outcome stream")
    comparison["outcome"] = {"url":OUTCOME,"sha256":source.sha.hexdigest(),"bytes":size,"etag":etag,
                             "rows":source_rows,"matched_exposure_hits":matched,"high_confidence_all_populations":complete,
                             "selected_rows_sha256":digest(outcome_file)}
    (a.out/"source.json").write_text(json.dumps(comparison,indent=2)+"\n")

if __name__ == "__main__": main()
