"""Compare packaged numeric-vector rntransform to stock GenABEL using observed or control traits."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def rows(path):
    with path.open(newline="", encoding="utf8") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def checked(command, expected=0):
    run = subprocess.run(list(map(str, command)), capture_output=True, text=True)
    if run.returncode != expected:
        raise RuntimeError(f"Expected status {expected}, got {run.returncode}: {run.stderr[-1000:]}")
    return run


def transform(jar, source, traits, out, status=0):
    return checked(["java", "-jar", jar, "genabel", "rntransform", "--phenotypes", source,
                    "--trait", ",".join(traits), "--out", out, "--no-config", "--no-log"], status)


def evaluate(jar, rscript, source, root):
    sample = rows(source)
    traits = sample[0][1:]
    original = root / "reference.tsv"
    checked([rscript, "--vanilla", Path(__file__).with_suffix(".R"), source, original])
    with gzip.open(root/"input.tsv.gz", "wb") as stream:
        stream.write(source.read_bytes())
    transform(jar, root/"input.tsv.gz", traits, root/"java")
    a, b = rows(original), rows(root/"java"/"rank-normal.tsv")
    if a[0] != b[0] or a[0] != sample[0] or [r[0] for r in a] != [r[0] for r in b] or [r[0] for r in a] != [r[0] for r in sample]:
        raise ValueError("ID order or output columns differ")
    finite = missing = 0
    maximum = 0.0
    for left, right in zip(a[1:], b[1:], strict=True):
        for x, y in zip(left[1:], right[1:], strict=True):
            if x == "NA" or y == "NA":
                if x != y:
                    raise ValueError("Missing-value masks differ")
                missing += 1
            else:
                diff = abs(float(x)-float(y))
                if not math.isfinite(diff) or diff > 2e-12:
                    raise ValueError(f"Rank-normal difference {diff} exceeds tolerance")
                finite += 1
                maximum = max(diff, maximum)
    return dict(samples=len(sample)-1, traits=len(traits), finite=finite, missing=missing,
                maximum_absolute_difference=maximum, input_sha256=hashlib.sha256(source.read_bytes()).hexdigest())


def run(args):
    root = args.output
    root.mkdir(parents=True, exist_ok=False)
    cases = {}
    for arg in args.table:
        name, file = arg.split("=", 1)
        if Path(name).name != name or not name or name in cases:
            raise ValueError("Each table needs a unique case name")
        sub = root/name
        sub.mkdir()
        cases[name] = evaluate(args.jar, args.rscript, Path(file), sub)
    sub = root/"controls"
    sub.mkdir()
    observed = sub/"values.tsv"
    with observed.open("w",newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["id","ties_at_max","middle_ties","infinity","both_infinities","all_missing","signed_zero"])
        for i, values in enumerate(zip([1,2,3,4,4,"NA",6,6],[3,1,2,2,"NA",8,9,10],
                                       [1,2,3,"Inf",4,5,6,"NA"],[1,2,3,"Inf",4,"-Inf",6,7],
                                       ["NA","NaN","","NA","NaN","","NA","NA"],[-3,-2,-1,"-0","0",0,1,2])):
            writer.writerow([f"ID{8-i}",*values])
    cases["controls"] = evaluate(args.jar, args.rscript, observed, sub)
    failure = {}
    for label, values in {"constant":[1,1,1,"NA"],"binary":[1,2,1,"NA"]}.items():
        p = root/(label+".tsv")
        p.write_text("id\tvalid\tinvalid\n"+"".join(f"v{i}\t{i}\t{v}\n" for i,v in enumerate(values)))
        stock = subprocess.run([args.rscript,"--vanilla",Path(__file__).with_suffix(".R"),p,root/(label+"-r.tsv")],
                               capture_output=True, text=True)
        if stock.returncode == 0:
            raise RuntimeError("Original R unexpectedly accepted "+label)
        out = root/(label+"-java")
        transform(args.jar, p, ["valid","invalid"], out, 2)
        if (out/"rank-normal.tsv").exists():
            raise RuntimeError("Rank-normal results left after failed "+label+" control")
        failure[label] = dict(original_exit=stock.returncode, java_exit=2, result_table=False)
    out = root/"missing-java"
    transform(args.jar, root/"absent.tsv", ["probe"], out, 3)
    if (out/"rank-normal.tsv").exists():
        raise RuntimeError("Missing table left rank-normal results")
    return dict(jar_sha256=hashlib.file_digest(args.jar.open("rb"),"sha256").hexdigest(), version="1.8-0",
                cases=cases, failures=failure, missing_input_exit=3, tolerance=2e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--rscript",required=True)
    parser.add_argument("--table",action="append",default=[],metavar="NAME=PATH")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    result = run(args)
    (args.output/"RANK-NORMAL.json").write_text(json.dumps(result,indent=2)+"\n")
