"""Check every native pre-device vertex, edge and path field against original ggraph/igraph.
Run native_original.R first in the same directory with the pinned R environment.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess


CASES = {
    "highschool-arc": ("linear", "arc", 100, 500),
    "highschool-fr": ("fr", "link", 100, 500),
    "weighted-fr": ("fr", "link", 13, 17),
    "folded-arc": ("manual", "arc", 23, 0),
    "link0": ("manual", "link0", 2, 0),
}
NUMERIC = {"x", "y", "xend", "yend", "index", "edge_width", "w"}


def hash_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def numeric(x):
    return float("nan") if x == "NA" else float(x)


def compare(expected, observed, tolerance=1e-10):
    with expected.open(encoding="utf-8", newline="") as a, observed.open(encoding="utf-8", newline="") as b:
        left, right = csv.DictReader(a, delimiter="\t"), csv.DictReader(b, delimiter="\t")
        assert set(left.fieldnames) <= set(right.fieldnames), (expected, observed, left.fieldnames, right.fieldnames)
        fields = list(left.fieldnames)
        rows = finite = special = 0
        maximum = 0.0
        for i, (ref, actual) in enumerate(itertools.zip_longest(left, right), 1):
            assert ref is not None and actual is not None, (expected, i, "length")
            rows += 1
            for key in fields:
                if key not in NUMERIC:
                    assert ref[key] == actual[key], (observed.name, i, key, ref[key], actual[key])
                    continue
                x, y = numeric(ref[key]), numeric(actual[key])
                if math.isfinite(x) and math.isfinite(y):
                    finite += 1
                    err = abs(x-y)
                    maximum = max(err, maximum)
                    assert err <= tolerance, (observed, i, key, x, y, err)
                else:
                    special += 1
                    assert (math.isnan(x) and math.isnan(y)) or x == y, (observed, i, key, x, y)
        return {"rows": rows, "fields": fields, "finite_numbers": finite, "nonfinite_numbers": special,
                "max_abs_error": maximum, "all_fields_within_tolerance": True}


def run(java, jar, op, args, dest):
    proc = subprocess.run([str(java), "-jar", str(jar), "ggraph", op, *map(str,args),"--out", str(dest)],
                          capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError((op, dest, proc.returncode, proc.stderr[-500:]))
    return dest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oracle", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--receipt", type=Path, required=True)
    opt = p.parse_args()
    opt.out.mkdir(parents=True,exist_ok=False)
    result = {}
    for case, (layout, geom, n, iterations) in CASES.items():
        f = opt.oracle/case
        dest = opt.out/case
        dest.mkdir()
        nodes, edges = f/"vertices.tsv", f/"edges.tsv"
        rec = result[case] = {}
        if layout != "manual":
            args = ["--nodes",nodes,"--edges",edges,"--algorithm",layout]
            if layout=="fr":
                args.extend(["--seed",47,"--iterations",iterations])
            if case=="weighted-fr":
                args.extend(["--weights","attraction"])
            nodes = run(opt.java,opt.jar,"layout",args,dest/"layout")/"nodes.tsv"
            rec["layout"] = compare(f/"original-nodes.tsv",nodes)
        args = ["--nodes",nodes,"--edges",edges,"--geometry",geom,"--width-column","w","--width-min",.5,"--width-max",1.5]
        if geom != "link0":
            args.extend(["--points",n])
        if case=="folded-arc":
            args.extend(["--strength",-.4,"--fold","true"])
        prod = run(opt.java,opt.jar,"edge-paths",args,dest/"geometry")
        for product in ["nodes","edges","paths"]:
            rec[product] = compare(f/("original-"+product+".tsv"),prod/(product+".tsv"))
        if geom=="arc":
            rec["controls"] = compare(f/"original-controls.tsv",prod/"control-points.tsv")
    receipt = {"status":"PASS","jar_sha256":hash_file(opt.jar),"ggraph_version":"2.1.0","igraph_version":"2.0.3",
               "ggforce_version":"0.4.1","ggplot2_version":"3.4.4","scales_version":"1.3.0",
               "original_oracle_sha256":hash_file(Path(__file__).with_name("native_original.R")),
               "numeric_absolute_tolerance":1e-10,"cases":result,
               "scope":"Complete bundled highschool (1957/58) and separate discriminating geometry and attraction-weight controls. Coordinates are before device-space capping, arrowheads and text placement."}
    opt.receipt.write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
