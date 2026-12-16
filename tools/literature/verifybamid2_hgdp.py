"""Fit the stock VerifyBamID2 estimator to ten published HGDP low-coverage alignments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess

STOCK_SHA = "d7f90ed995ea756ed29cc962a6ed1cf9bf9eaf7eb7f5a46d1a3898c49621d1f1"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def seqdict(header):
    result = {}
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            d = dict(t.split(":", 1) for t in line.split("\t")[1:])
            result[d["SN"]] = (int(d["LN"]), d["M5"])
    return result


def failed(work, cram, code, evidence):
    """Retain partial files and the nonzero exit. Never admit these values to the cohort filter."""
    files = {p.name:sha(p) for p in work.glob("fit.*") if p.is_file()}
    record = dict(donor=cram.name.split(".")[0], status="upstream_failed", upstream_returncode=code,
                  cram_sha256=sha(cram), binary_sha256=STOCK_SHA, partial_files=files, exit_evidence=evidence,
                  admitted_to_filter=False, action="Inspect the original exit and log. A complete-looking table cannot establish a successful run.")
    (work/"failed.json").write_text(json.dumps(record, indent=2)+"\n")
    return record


def fit(args, cram, dictionary):
    donor = cram.name.split(".")[0]
    work = args.stage / "direct" / donor
    work.mkdir(parents=True, exist_ok=True)
    saved = work / "completed.json"
    if saved.exists():
        row = json.loads(saved.read_text())
        if row["cram_sha256"] != sha(cram) or any(sha(work / f) != v for f,v in row["tables"].items()):
            raise ValueError("Retained fit differs from its input or output checksums")
        return row
    if (work/"failed.json").exists():
        row = json.loads((work/"failed.json").read_text())
        if row["cram_sha256"] != sha(cram) or row["upstream_returncode"] == 0 or row["admitted_to_filter"]:
            raise ValueError("Invalid upstream failure receipt")
        return row
    header = subprocess.check_output(["samtools", "view", "--no-PG", "-H", str(cram)], text=True)
    samples = {t[3:] for line in header.splitlines() if line.startswith("@RG\t") for t in line.split("\t") if t.startswith("SM:")}
    if seqdict(header) != dictionary or samples != {donor}:
        raise ValueError("Incompatible reference or sample identity " + donor)
    bam = work / "reads.bam"
    fasta = args.stage / "reference/Homo_sapiens_assembly38.fasta"
    subprocess.run(["samtools", "view", "--no-PG", "-@", "1", "-T", str(fasta), "-b", "-o", str(bam), str(cram)], check=True)
    subprocess.run(["samtools","quickcheck","-v",str(bam)], check=True)
    subprocess.run(["samtools","index",str(bam)], check=True)
    idx = [line.split("\t") for line in subprocess.check_output(["samtools","idxstats",str(bam)],text=True).splitlines()]
    panel = args.stage / "reference/1000g.phase3.100k.b38.vcf.gz.dat"
    cmd = [str(args.stock),"--BamFile",str(bam),"--Reference",str(fasta),"--SVDPrefix",str(panel),"--Output",
           str(work/"fit"),"--NumPC","4","--NumThread","1","--Seed","12345","--OutputPileup"]
    with (work/"run.log").open("wb") as log:
        result = subprocess.run(cmd,stdout=log,stderr=log)
    if result.returncode:
        return failed(work,cram,result.returncode,{"log_sha256":sha(work/"run.log")})
    with (work/"fit.selfSM").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    if len(rows) != 1 or int(rows[0]["#READS"]) <= 0 or not 0 <= float(rows[0]["FREEMIX"]) <= 1:
        raise ValueError("Missing or uninformative fit for " + donor)
    tables = {p.name:sha(p) for p in work.glob("fit.*") if p.suffix.lower() in (".selfsm",".ancestry",".pileup")}
    if {k.lower() for k in tables} != {"fit.selfsm","fit.ancestry","fit.pileup"}:
        raise ValueError("Incomplete stock output for " + donor)
    row = dict(donor=donor,cram_sha256=sha(cram),decoded_bam_sha256=sha(bam),index_sha256=sha(Path(str(bam)+".bai")),
               binary_sha256=STOCK_SHA,mapped_records=sum(int(r[2]) for r in idx),
               aligned_contigs=[r[0] for r in idx if int(r[2]) > 0],dictionary_records=len(dictionary),
               command=cmd,tables=tables,reported=rows[0],downsampling_in_header=any("-s 0.004" in l for l in header.splitlines()))
    saved.write_text(json.dumps(row,indent=2)+"\n")
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",required=True,type=Path)
    p.add_argument("--stock",required=True,type=Path)
    args = p.parse_args()
    if sha(args.stock) != STOCK_SHA:
        raise ValueError("Unexpected VerifyBamID2 2.0.1 binary")
    sources = json.loads((args.stage/"hgdp-inputs.json").read_text())
    if any(sha(args.stage/r["file"]) != r["sha256"] for r in sources["objects"]):
        raise ValueError("The public input files changed")
    crams = sorted((args.stage/"input").glob("*.cram"))
    dictionary = seqdict((args.stage/"reference/Homo_sapiens_assembly38.dict").read_text())
    if len(crams) != 10 or len(dictionary) != 3366:
        raise ValueError("Incomplete input collection or reference dictionary")
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(lambda c: fit(args,c,dictionary),crams))
    for row in rows:
        row.setdefault("status","complete")
    (args.stage/"direct-cohort.private.json").write_text(json.dumps(rows,indent=2)+"\n")
    print(sum(r["status"] == "complete" for r in rows), "complete;", sum(r["status"] == "upstream_failed" for r in rows), "failed")


if __name__ == "__main__":
    main()
