"""Check packaged matrix outputs against native_oracle.R. Uses generated synthetic inputs only."""
import argparse
import csv
import math
from concurrent.futures import ThreadPoolExecutor
import subprocess
import tempfile
from pathlib import Path


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def compare(actual, reference):
    left = read_table(actual)
    right = read_table(reference)
    if len(left) != len(right) or left[0] != right[0]:
        raise ValueError(f"{actual.name}: row or column axis differs")
    cells = 0
    for a, r in zip(left[1:], right[1:]):
        if a[0] != r[0] or len(a) != len(r):
            raise ValueError(f"{actual.name}: different row {a[0]!r}")
        for x, y in zip(a[1:], r[1:]):
            if not math.isclose(float(x), float(y), rel_tol=2e-10, abs_tol=0):
                raise ValueError(f"{actual.name}: {x} differs from reference {y}")
            cells += 1
    return cells



def decode_vector(value):
    if not value:
        return []
    return [None if token == "." else bytes.fromhex(token[1:]).decode("utf-8")
            for token in value.split(",")]


def write_set(path, name, members):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("set", "gene", "missing"))
        for identifier in members or [None]:
            writer.writerow((name, identifier or "", "true" if identifier is None else "false"))


def compare_pair(inputs, expected, args):
    if inputs["case"] != expected["case"]:
        raise ValueError("Mismatched fixture and original case IDs")
    with tempfile.TemporaryDirectory(prefix="geneoverlap-pair-") as scratch:
        stage = Path(scratch)
        out = stage / "result"
        for key in ("a", "b"):
            write_set(stage / f"{key}.tsv", key, decode_vector(inputs[key]))
        cmd = [args.java, "-jar", str(args.jar), "geneoverlap", "pair",
               "--sets-a", str(stage / "a.tsv"), "--sets-b", str(stage / "b.tsv"),
               "--genome-size", inputs["genome"], "--out", str(out)]
        p = subprocess.run(cmd, text=True, capture_output=True)
        if expected["status"] == "error" and p.returncode == 2:
            return
        if expected["status"] != "tested" or p.returncode != 0:
            raise ValueError(f"{inputs['case']}: unexpected status {p.returncode}: {p.stderr}")
        header, values = read_table(out / "overlaps.tsv")
        actual = dict(zip(header, values))
        cols = {"size_a": "sizeA", "size_b": "sizeB", "neither": "neither",
                "a_only": "onlyA", "b_only": "onlyB", "intersection": "both",
                "jaccard": "jaccard", "odds_ratio": "odds", "p_value": "p"}
        for name, ref in cols.items():
            if not math.isclose(float(actual[name]), float(expected[ref]), rel_tol=2e-10, abs_tol=0):
                raise ValueError(f"{inputs['case']}: {name}={actual[name]}, expected {expected[ref]}")
        if int(actual["union"]) != len(decode_vector(expected["union"])):
            raise ValueError(f"{inputs['case']}: wrong union size")
        ids = [r[2] for r in read_table(out / "intersections.tsv")[1:]]
        if ids != decode_vector(expected["intersection"]):
            raise ValueError(f"{inputs['case']}: intersection IDs or order differ")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--pairs", action="store_true", help="Also run every pair fixture through java -jar")
    parser.add_argument("--jobs", type=int, default=1, help="Parallel pair runs (default 1)")
    args = parser.parse_args()
    matrices = {"p-values.tsv": "pval", "odds-ratios.tsv": "odds.ratio",
                "counts.tsv": "intersection", "jaccard.tsv": "Jaccard", "union-counts.tsv": "union"}
    compared = 0
    for kind in ("self", "rect"):
        for method in ("none", "BH", "BY", "fdr", "holm", "hochberg", "hommel", "bonferroni"):
            with tempfile.TemporaryDirectory(prefix="geneoverlap-matrix-") as scratch:
                out = Path(scratch) / "scores"
                cmd = [args.java, "-jar", str(args.jar), "geneoverlap", "matrix",
                       "--sets-a", str(args.reference / "sets-a.tsv"), "--genome-size", "50000",
                       "--adjust", method, "--out", str(out)]
                if kind == "rect":
                    cmd.extend(["--sets-b", str(args.reference / "sets-b.tsv")])
                p = subprocess.run(cmd, text=True, capture_output=True)
                if p.returncode:
                    raise RuntimeError(f"{kind}/{method}: return code {p.returncode}: {p.stdout} {p.stderr}")
                fields = dict(matrices)
                fields["adjusted-p-values.tsv"] = f"adj-{method}"
                for name, target in fields.items():
                    compared += compare(out / name, args.reference / f"{kind}-{target}.tsv")
    print(f"Passed 16 packaged matrix runs and {compared} matrix positions.")
    if args.pairs:
        with (args.reference / "fixtures.tsv").open(encoding="utf-8", newline="") as f, \
             (args.reference / "reference.tsv").open(encoding="utf-8", newline="") as r:
            cases = list(zip(csv.DictReader(f, delimiter="\t"), csv.DictReader(r, delimiter="\t"), strict=True))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for _ in pool.map(lambda pair: compare_pair(*pair, args), cases):
                pass
        print(f"Passed all {len(cases)} packaged pair controls, including original input errors.")


if __name__ == "__main__":
    main()
