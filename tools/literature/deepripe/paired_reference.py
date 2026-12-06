"""Compare native paired-disruption statistics to R on traceable subsets of P238's public scores."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import openpyxl


def sha(path):
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024*1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("workbook", "jar", "java", "rscript", "out"):
        ap.add_argument("--"+key, required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    book = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        sheet = book["CMC_DeepRiPE_RBPs"]
        source = [row for row in sheet.values if row[:2] == ("MTPAP", "eCLIP_K562_low")]
    finally:
        book.close()
    if len(source)!=192:
        raise ValueError("Restore the original P238 Table S3")
    # Each index refers to an actual published SNP/exon score row. The pairings are numerical controls.
    groups = {"seven": [(i,i+100) for i in range(7)],
              "seventy": [(i,i+100) for i in range(70)],
              "ties": [(0,1),(1,0),(2,2),(3,4),(4,3),(5,6)],
              "zeros": [(0,0),(1,1)], "partial_missing": [(0,1),(2,3)]}
    matched = args.out/"numeric-control-pairs.tsv"
    with matched.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["cohort","model","rbp","draw","pair_id","case_variant","control_variant",
                         "case_ref_score","case_alt_score","control_ref_score","control_alt_score"])
        for draw,pairs in groups.items():
            for pos,(i,j) in enumerate(pairs,1):
                left,right = source[i],source[j]
                control_alt = "NA" if draw=="partial_missing" and pos==1 else right[4]
                writer.writerow(["CMC",left[1],left[0],draw,str(pos),left[2],right[2],
                                 left[3],left[4],right[3],control_alt])
    output = args.out/"native"
    proc = subprocess.run([str(args.java),"-jar",str(args.jar),"deepripe","paired-disruption",
                           "--pairs",str(matched),"--out",str(output)], check=True, capture_output=True)
    if b"unavailable scores" not in proc.stderr:
        raise ValueError("Expected a warning for the intentionally incomplete numerical control")
    rfile = args.out/"r.tsv"
    oracle = Path(__file__).with_name("paired_reference.R")
    r_env = dict(os.environ, LC_ALL="C", LANG="C")
    version = subprocess.check_output([str(args.rscript),"--vanilla",str(oracle),str(matched),str(rfile)],
                                      env=r_env, text=True).strip()
    independent = {r["draw"]:r for r in rows(rfile)}
    actual = {r["draw"]:r for r in rows(output/"signed-rank.tsv")}
    if actual.keys()!=independent.keys() or actual.keys()!=groups.keys():
        raise ValueError("Missing matched control draw")
    errors = []
    for draw, original in independent.items():
        result = actual[draw]
        if int(result["nonzero_pairs"])!=int(original["nonzero"]) or float(result["V"])!=float(original["statistic"]):
            raise ValueError("Signed statistic or eligible pair count disagrees for "+draw)
        if original["p"]=="NA":
            if result["p_greater"]!="NA":
                raise ValueError("Unexpected P value for uninformative control")
        else:
            err = abs(float(result["p_greater"])-float(original["p"]))
            if not math.isfinite(err) or err>1e-12:
                raise ValueError("One-sided P value differs for "+draw)
            errors.append(err)
    report = dict(status="PASS",jar_sha256=sha(args.jar),workbook_sha256=sha(args.workbook),
                  r_version=version,oracle_sha256=sha(oracle),openpyxl_version=openpyxl.__version__,
                  source_sheet="CMC_DeepRiPE_RBPs",source_rbp="MTPAP",source_model="eCLIP_K562_low",
                  pair_rows=sum(map(len,groups.values())),native=actual,r=independent,
                  max_absolute_p_difference=max(errors),
                  scope="These software tests reuse genuine query scores in specified illustrative pairs. The authors' 1,000 matched random control sets were not deposited in this workbook.")
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
