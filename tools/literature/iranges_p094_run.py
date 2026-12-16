"""Run all P094 coordinate comparisons through a packaged IRanges route and verify every emitted row."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

SERIES = ("cage-adjusted", "cage-unadjusted", "snp", "h3k27ac", "cs17")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def verify(args):
    args.out.mkdir(parents=True)
    prepare=json.loads((args.prepared/"PREPARE.json").read_bytes())
    query=table(args.prepared/"query.tsv")
    if digest(args.prepared/"query.tsv")!=prepare["query_sha256"]:
        raise ValueError("P094 query identity differs")
    results={}
    operation="overlaps" if args.mode=="native" else "overlaps-original"
    for name in SERIES:
        dst=args.out/name
        subject_path=args.prepared/(name+"-subject.tsv")
        opts=["--query",args.prepared/"query.tsv","--subject",subject_path,"--out",dst]
        if args.mode=="original":
            opts.extend(["--rscript",args.rscript,"--runtime-version",args.runtime_version])
            if args.r_library:
                opts.extend(["--r-library",args.r_library])
        proc=subprocess.run([args.java,"-jar",args.jar,"iranges",operation,*opts,"--no-config","--no-log"],capture_output=True)
        if proc.returncode:
            raise RuntimeError(f"{name} exited {proc.returncode}: "+proc.stderr.decode("utf8",errors="replace")[-1500:])
        status=json.loads((dst/"analysis-status.json").read_bytes())
        if status["exit_code"] or not status["status"].startswith("completed"):
            raise ValueError(status)
        subject=table(subject_path)
        exp=args.prepared/(name+"-expected.tsv")
        if digest(exp)!=prepare["series"][name]["expected_sha256"]:
            raise ValueError("Original comparison data differ")
        expected=table(exp)
        actual=table(dst/"hits.tsv")
        if len(expected)!=len(actual):
            raise ValueError(f"{name}: expected {len(expected)} hits, got {len(actual)}")
        counts=[0]*len(query)
        for ref,hit in zip(expected,actual):
            i,j=int(ref["query"]),int(ref["subject"])
            if ((int(hit["query_index"]),int(hit["subject_index"]),int(hit["overlap_width"]))!=(i,j,int(ref["width"])) or
                (hit["query_id"],hit["subject_id"])!=(query[i-1]["id"],subject[j-1]["id"])):
                raise ValueError(f"{name} hit or order differs for {i},{j}")
            counts[i-1]+=1
        count_rows=table(dst/"counts.tsv")
        if len(count_rows)!=len(query):
            raise ValueError("Missing a query count")
        for i,row in enumerate(count_rows):
            if (int(row["query_index"]),row["query_id"],int(row["hits"]))!=(i+1,query[i]["id"],counts[i]):
                raise ValueError(f"{name} count differs at query {i+1}")
        subset=table(dst/"subset.tsv")
        if subset!=[row for row,n in zip(query,counts) if n]:
            raise ValueError(f"{name} subset content or order differs")
        results[name]=dict(hit_rows=len(actual),count_rows=len(count_rows),subset_rows=len(subset),status=status["status"],
                           subject_input_sha256=digest(subject_path),output_sha256={
                               f:digest(dst/f) for f in ("hits.tsv","counts.tsv","subset.tsv")})
    return dict(jar_sha256=digest(args.jar),verifier_sha256=digest(Path(__file__)),route=operation,
                requested_version=args.runtime_version if args.mode=="original" else None,
                prepared_sha256=digest(args.prepared/"PREPARE.json"),series=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","prepared","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--mode",choices=("native","original"),required=True)
    p.add_argument("--rscript")
    p.add_argument("--r-library")
    p.add_argument("--runtime-version",default="2.40.0")
    args=p.parse_args()
    if args.mode=="original" and not args.rscript:
        p.error("The original route requires --rscript")
    proof=verify(args)
    (args.out/"RUN.json").write_text(json.dumps(proof,indent=2)+"\n",encoding="utf8")
