# SPDX-License-Identifier: GPL-3.0-or-later
"""Check six native MuCor reports against selected original reporting statements."""
import argparse
import ast
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from textwrap import dedent
from types import SimpleNamespace
import warnings

import numpy as np
import pandas as pd


REVISION = "b0afaf108a358995907fe48a7c548113606df16a"
HASHES = {
    "mucor.py": "0083f0c00cf650f0cc470a6084c7e564abf37aac1dfc23917f113a89774541d4",
    "output.py": "a8e92829d90d424147e355d51487fa62a549a6d057c56b885eca5d988414955e",
}
KEYS = ["feature", "chr", "pos", "ref", "alt"]
COLUMNS = ["chr", "pos", "ref", "alt", "vf", "dp", "feature", "effect", "fc", "count", "freq", "sample", "source"]


def require(ok, context):
    if not ok:
        raise ValueError(context)


def original(source, rows, total, output):
    # Preserve the exact source statements for recurrence, reports and weighted fractions.
    # Bypass VCF parsing, HTSeq and obsolete Excel serialization.
    scripts = {}
    for filename, digest in HASHES.items():
        content = (source / filename).read_bytes()
        require(sha256(content).hexdigest() == digest, f"Restore the pinned {filename}")
        scripts[filename] = content.decode("utf8")
    main = scripts["mucor.py"]
    block = main[main.index("    countSeries ="):main.index("    return varDF, knownFeatures, gas")]
    frame = pd.DataFrame(rows)
    frame["count"], frame["freq"] = "", ""
    state = {"pd": pd, "np": np, "total": total, "varDF": frame[COLUMNS].copy()}
    exec(compile(dedent(block), "mucor.py", "exec"), state)

    tree = ast.parse(scripts["output.py"])
    definitions = [node for node in tree.body if isinstance(node, (ast.ClassDef, ast.FunctionDef))
                   and node.name in ("Writer", "mySort", "wavg", "collapseVariantDetails")]
    exec(compile(ast.Module(body=definitions, type_ignores=[]), "output.py", "exec"), state)
    writer = object.__new__(state["Writer"])
    writer.data = state["varDF"]
    writer.config = SimpleNamespace(outputFormats=["txt", "longtxt"])
    writer.outputDirName = str(output)
    writer.attempted_formats = []
    writer.file_names = {"counts": "counts.tsv", "txt": "variant_details.tsv",
                         "longtxt": "long_variant_details.tsv"}
    writer.Counts()
    writer.VariantDetails()
    writer.LongVariantDetails()
    # Evaluate unmodified assignments creating outDF up to the Excel writer.
    cls = next(n for n in definitions if n.name == "Writer")
    matrices = {}
    for method, table in [("FeatureXSample", "feature_by_sample"),
                          ("Feature_and_MutationXSample", "feature_and_mutation_by_sample"),
                          ("Feature_and_MutationXSampleVAF", "feature_and_mutation_by_sample_vaf")]:
        body = next(n.body for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == method)
        assignments = [n for n in body if isinstance(n, ast.Assign)
                       and ast.unparse(n.targets[0]) in ("groupedDF", "outDF", "outDF.index")]
        state.pop("outDF", None)
        exec(compile(ast.Module(body=assignments, type_ignores=[]), "output.py", "exec"), state)
        matrices[table] = state["outDF"].fillna(0)
    return matrices


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(dest, original_dir, matrices):
    checks = {}
    for name in ("counts", "variant_details", "long_variant_details"):
        expected, actual = [read(folder / (name + ".tsv")) for folder in (original_dir, dest)]
        key = (lambda r: (r["FeatureName"],)) if name == "counts" else (
            lambda r: tuple(r[c] for c in [*KEYS, "sample", "source"]))
        require(len(expected) == len(actual) > 0, name + " length")
        for older, newer in zip(sorted(expected, key=key), sorted(actual, key=key)):
            require(older.keys() == newer.keys(), name + " fields")
            for column, value in older.items():
                if column in ("WeightedHits", "AverageWeight", "freq", "vf"):
                    np.testing.assert_allclose([float(v) for v in value.split(",")],
                                               [float(v) for v in newer[column].split(",")], rtol=1e-12, atol=1e-14)
                else:
                    require(value == newer[column], f"{name} {column} {value} != {newer[column]}")
        checks[name] = len(actual)
    for name, df in matrices.items():
        rows = read(dest / (name + ".tsv"))
        labels = ["feature"] if name == "feature_by_sample" else KEYS
        require(list(rows[0]) == labels + list(df.columns), name + " columns")
        require(len(rows) == len(df), name + " rows")
        actual = {tuple(row[k] for k in labels): [float(row[col]) for col in df.columns] for row in rows}
        for idx, expected in df.iterrows():
            key = tuple(map(str, idx)) if isinstance(idx, tuple) else (str(idx),)
            np.testing.assert_allclose(expected.to_numpy(), actual[key], rtol=1e-12, atol=1e-14)
        checks[name] = len(rows)
    return checks


def exercise(args, root):
    schema = ["sample", "source", "chr", "pos", "ref", "alt", "feature", "vf", "dp", "effect", "fc"]
    rows = [dict(zip(schema, values)) for values in [
        ("S1", "first",  "1", 12, "A",  "G", "F1", .10, 20, "aa", "known"),
        ("S1", "second", "1", 12, "A",  "G", "F1", .40, 60, "ab", "?"),
        ("S2", "first",  "1", 12, "A",  "G", "F1", .02, 15, "aa", "known"),
        ("S3", "first",  "1", 12, "AT", "G", "F2", .25, 25, "ac", "?"),
        ("S3", "second", "2", 12, "T",  "A", "F1", .40, 90, "ae", ""),
        ("S3", "first",  "2", 15, "G",  "T", "F1", .01, 20, "ad", ""),
        ("S4", "first",  "1", 12, "A",  "C", "F1", .15, 14, "ag", ""),
        ("S4", "second", "3", 19, "C",  "T", "F2", .01, 13, "ah", ""),
        ("S2", "second", "1", 17, "C", "CT", "",   .19, 70, "ai", "?"),
    ]]
    ids = ["S5", "S2", "S4", "S1", "S3"]
    calls = root / "calls.tsv"
    samples = root / "samples.tsv"
    samples.write_text("sample\n" + "\n".join(ids) + "\n", encoding="utf8")

    def run(name, profile, status=0):
        dest = root / name
        proc = subprocess.run([args.java, "-jar", args.jar, "mucor", "aggregate", "--input", calls,
                               "--samples", samples, "--profile", profile, "--out", dest, "--no-config", "--no-log"],
                              cwd=root, timeout=120, capture_output=True, text=True)
        require(proc.returncode == status, proc.stdout + proc.stderr)
        require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == status, "status")
        if status:
            marker = {2: "FAIL2", 3: "SKIP3"}[status]
            require(marker in proc.stderr and marker in (dest / "WARNINGS.md").read_text(), "diagnostic")
            require(not any(dest.glob("*.tsv")), "partial output")
        return dest

    result = {}
    run("missing", "prepared", 3)
    with calls.open("w", newline="", encoding="utf8") as stream:
        tsv = csv.DictWriter(stream, fieldnames=schema, delimiter="\t")
        tsv.writeheader()
        tsv.writerows(rows)
    for profile in ("prepared", "r006"):
        dest = run(profile, profile)
        # Apply the two published numeric rules separately before invoking MuCor reports.
        retained = rows if profile == "prepared" else [r for r in rows if r["vf"] >= .02 and r["dp"] >= 15]
        ref = root / ("reference-" + profile)
        ref.mkdir()
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter("always")
            matrices = original(args.source, retained, len(ids), ref)
        result[profile] = compare(dest, ref, matrices)
        result[profile]["reference_warnings"] = sorted({w.category.__name__ for w in messages})
        rejected = [int(row["record"]) for row in read(dest / "excluded.tsv")]
        require(rejected == ([] if profile == "prepared" else [6, 7, 8]), "numeric exclusions")
    samples.write_text("sample\nS1\nS2\nS3\n", encoding="utf8")
    run("unlisted", "prepared", 2)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("source", "java", "jar", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    args.java = args.java.absolute()
    args.jar = args.jar.absolute()
    require(not args.out.exists(), "Choose a new report path")
    with TemporaryDirectory(dir=args.source.absolute()) as work:
        reports = exercise(args, Path(work))
    with args.jar.open("rb") as stream:
        digest = sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    result = {"command": "mucor", "jar_sha256": digest.hexdigest(), "status": "PASS",
              "numpy": np.__version__, "pandas": pd.__version__, "source_revision": REVISION,
              "source_sha256": HASHES, "missing_input": 3, "unlisted_sample": 2, "matching_rows": reports}
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
