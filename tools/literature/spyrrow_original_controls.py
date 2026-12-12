# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged Spyrrow CLI to the earlier independent upstream matrices."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import zipfile


def archived_json(archive, records, name):
    key = next(k for k in records if k.endswith("/communication-original-1/original/" + name))
    digest = records[key]["sha256"]
    data = archive.read("objects/" + digest)
    if len(data) != records[key]["bytes"] or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Frozen control digest differs for " + name)
    return json.loads(data)


def write_tsv(file, header, rows):
    with gzip.open(file, "wt", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join(map(str, row)) + "\n")


def input_tables(case, directory):
    directory.mkdir()
    expr = case["expression"]
    if case.get("dtype") == "float32":
        expr = [[struct.unpack("<f", struct.pack("<f", val))[0] for val in row] for row in expr]
    files = [directory / (n + ".tsv.gz") for n in ["expression", "coordinates", "interactions"]]
    write_tsv(files[0], ["cell", *case["genes"]], ([c, *row] for c, row in zip(case["cells"], expr)))
    # Reverse coordinate order to test identity joins and retain expression order.
    write_tsv(files[1], ["cell", "x", "y"], reversed(list(zip(case["cells"], case["x"], case["y"]))))
    write_tsv(files[2], ["ligand", "receptor"], zip(case["ligands"], case["receptors"]))
    return files


def execute(args, directory, files, threshold, engine, expected=0, python=None):
    out = directory / engine
    command = [args.java, "-jar", str(args.jar), "spyrrow", "communication", "--expression", str(files[0]),
               "--coordinates", str(files[1]), "--interactions", str(files[2]), "--distance",
               str(threshold), "--out", str(out), "--no-config", "--no-log"]
    if python:
        command.extend(["--python", str(python)])
    run = subprocess.run(command, text=True, encoding="utf-8", capture_output=True, timeout=args.timeout)
    warning_file = out / "WARNINGS.md"
    diagnostic = warning_file.read_text(encoding="utf-8") if warning_file.is_file() else ""
    if run.returncode != expected:
        raise RuntimeError(f"{directory.name} / {engine}: expected {expected}, got {run.returncode}. "
                           f"{run.stdout[-600:]} {run.stderr[-600:]} {diagnostic[-600:]}")
    output = out / "scores.tsv.gz"
    if output.is_file() != (expected == 0) or list(out.glob(".spyrrow-original-*")):
        raise ValueError("Unexpected score or leftover private adapter files in " + str(out))
    if expected:
        if not diagnostic:
            raise ValueError("Missing actionable WARNINGS.md for " + engine)
        return diagnostic
    if python and ("'nam' is undefined" not in diagnostic or "3.10.5, siphash24" not in diagnostic):
        raise ValueError("Missing exact original runtime and import diagnostic")
    with gzip.open(output, "rt", encoding="utf-8", newline="") as stream:
        header = stream.readline().rstrip("\r\n").split("\t")
        rows = [line.rstrip("\r\n").split("\t") for line in stream]
    if header[0] != "cell_pair" or len(set(header)) != len(header):
        raise ValueError("Invalid or repeated labeled output columns")
    return dict(columns=header[1:], index=[r[0] for r in rows],
                values=[[float(v) for v in r[1:]] for r in rows])


def compare(observed, reference):
    a = observed["columns"]
    b = reference["columns"]
    if observed["index"] != reference["index"] or set(a) != set(b) or len(a) != len(b):
        raise ValueError("Output row order or column identity differs")
    permutation = {v: i for i, v in enumerate(a)}
    positions = [permutation[v] for v in b]
    compared = 0
    maximum = 0
    for have, want in zip(observed["values"], reference["values"]):
        if len(have) != len(a) or len(want) != len(b):
            raise ValueError("Ragged output")
        for column, target in zip(positions, want):
            x, y = have[column], float(target)
            if math.isnan(y):
                if not math.isnan(x):
                    raise ValueError("NaN mismatch")
            elif math.isinf(y) or x == 0.0 and y == 0.0:
                if x != y or math.copysign(1, x) != math.copysign(1, y):
                    raise ValueError("Infinite value or signed zero differs")
            else:
                if not math.isclose(x, y, rel_tol=2e-14, abs_tol=0):
                    raise ValueError(f"Score differs: {x}, {y}")
                maximum = max(maximum, abs(x - y))
            compared += 1
    return dict(values=compared, max_absolute_difference=maximum,
                reordered_columns=sum(x != y for x, y in zip(a, b)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--controls", required=True, type=Path, help="Existing controls.zip for Spyrrow")
    parser.add_argument("--python", required=True, type=Path, help="Source runtime using CPython 3.10.5")
    parser.add_argument("--missing-deps-python", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--timeout", default=300, type=float)
    args = parser.parse_args()
    args.jar, args.out = args.jar.resolve(), args.out.absolute()
    args.out.mkdir(parents=True, exist_ok=False)
    with zipfile.ZipFile(args.controls) as archive:
        records = json.loads(archive.read("logical-files.json"))["files"]
        cases = archived_json(archive, records, "cases.json")["cases"]
        reference = {r["id"]: r for r in archived_json(archive, records, "original-results.json")["cases"]}
    controls = []
    for case in cases:
        row = {"case": case["id"]}
        directory = args.out / case["id"]
        files = input_tables(case, directory)
        native = execute(args, directory, files, case["threshold"], "native")
        original = execute(args, directory, files, case["threshold"], "original", python=args.python)
        row.update(native_vs_original=compare(native, original),
                   original_vs_frozen_311=compare(original, reference[case["id"]]),
                   native_vs_frozen_311=compare(native, reference[case["id"]]))
        controls.append(row)
    supplemental = dict(genes=["L", "R"], cells=["A", "B", "C"],
                        expression=[[-4, -9], [-1, -16], ["NaN", "-Inf"]],
                        x=[0, 0.25, 0.5], y=[0, 0, 0], ligands=["L"], receptors=["R"])
    directory = args.out / "signed-nonfinite"
    files = input_tables(supplemental, directory)
    native = execute(args, directory, files, 1, "native")
    original = execute(args, directory, files, 1, "original", python=args.python)
    controls.append(dict(case="signed-nonfinite", native_vs_original=compare(native, original)))
    errors = []
    for name, expr, cutoff, diagnosis in [
        ("strict-empty-neighborhood", [[1, 1], [1, 1]], 1, "pair"),
        ("source-negative-root", [[-1, 1], [1, 1]], 2, "domain"),
    ]:
        case = dict(supplemental, cells=["A", "B"], x=[0, 1], y=[0, 0], expression=expr)
        directory = args.out / name
        files = input_tables(case, directory)
        for engine, interpreter in [("native", None), ("original", args.python)]:
            text = execute(args, directory, files, cutoff, engine, expected=2, python=interpreter)
            if diagnosis not in text.lower():
                raise ValueError("Missing " + diagnosis + " diagnostic")
            errors.append({"case":name,"engine":engine,"exit":2})
    for name, interpreter in [("missing-executable", args.out / "absent-cpython"),
                              ("missing-dependencies", args.missing_deps_python)]:
        if interpreter:
            text = execute(args, directory, files, 2, name, expected=3, python=interpreter)
            if "skip" not in text.lower() or "python" not in text.lower():
                raise ValueError("Missing runtime recovery diagnostic")
            errors.append({"case":name,"engine":"original","exit":3})
    result = dict(jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                  controls_zip_sha256=hashlib.sha256(args.controls.read_bytes()).hexdigest(),
                  original_python="3.10.5", hash_seed=0, comparisons=controls, diagnostics=errors)
    (args.out / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                           encoding="utf-8", newline="\n")
    print(json.dumps(dict(cases=len(controls), diagnostics=len(errors),
                          values_per_engine=sum(c["native_vs_original"]["values"] for c in controls))))


if __name__ == "__main__":
    main()
