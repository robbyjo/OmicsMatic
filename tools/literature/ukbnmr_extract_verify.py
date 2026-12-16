"""Compare native export and extraction operations with the R010 rewrite and original ukbnmr 2.2."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def run(*args):
    p = subprocess.run(list(map(str, args)), text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(f"{p.returncode} {p.stdout[-900:]} {p.stderr[-1100:]}")


def read(file):
    with file.open(newline="",encoding="utf-8") as stream:
        return list(csv.reader(stream,delimiter="\t"))


def compare(actual, reference):
    left, right = read(actual), read(reference)
    if not left or len(left) != len(right) or left[0] != right[0]:
        raise ValueError(f"{actual}: different row count or headers: {left[:1]} {right[:1]}")
    cells = 0
    for i,(a,b) in enumerate(zip(left[1:],right[1:]),2):
        if len(a) != len(left[0]) or len(a) != len(b):
            raise ValueError(f"{actual}:{i}: different row width")
        for key,x,y in zip(left[0],a,b):
            if x != y:
                if key in {"eid","visit_index"} or not math.isclose(float(x),float(y),rel_tol=5e-14,abs_tol=0):
                    raise ValueError(f"{actual}:{i}:{key}: cell differs")
            cells += 1
    return dict(rows=len(left)-1, columns=len(left[0]), all_cells=cells,
                reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["jar","rscript","measurements","work"]:
        parser.add_argument("--"+arg,required=True,type=Path)
    args = parser.parse_args()
    args.work.mkdir(exist_ok=False)
    run(args.rscript, "--vanilla", Path(__file__).with_suffix(".R"), args.work, args.measurements)
    cli = ["java", "-Xmx1g", "-jar", args.jar, "ukbnmr"]
    prep = args.work/"prepared"
    run(*cli, "prepare-rap", "--input", args.work/"rap.tsv", "--out", prep, "--no-config", "--no-log")
    if read(prep/"raw.tsv") != read(args.work/"r010.tsv"):
        raise ValueError("The R010 conversion differs from its original R substitution")
    report = {}
    for case in ["release", "donors", "ukbtools", "r010", "processed", "dictionary"]:
        out = args.work/("extracted-"+case)
        input_file = prep/"raw.tsv" if case == "r010" else args.work/(case+".tsv")
        run(*cli, "extract-biomarkers", "--input",input_file,"--out",out,"--no-config","--no-log")
        report[case] = compare(out/"biomarkers.tsv", args.work/(case+"-reference.tsv"))
    print(json.dumps(dict(package_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),correction_package="2.2",
                          measured_input_sha256=hashlib.sha256(args.measurements.read_bytes()).hexdigest(),
                          published_R010_rewrite_agreement=True,cases=report)))


if __name__ == "__main__":
    main()
