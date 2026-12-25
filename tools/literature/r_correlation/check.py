# SPDX-License-Identifier: GPL-3.0-or-later
"""Check grouped cor.test behavior and the P087 public expression reconstruction."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import zipfile
from pathlib import Path

from rcheck import compare


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, key):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {r[key]: r for r in rows}
    if len(result) != 19262 or len(rows) != len(result) or "" in result:
        raise ValueError(f"Check feature identifiers in {path}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "sources", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--prepared", type=Path, help="Reuse the same prepare.R output across builds")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    gsva = here.parents[2] / "docs/literature/gsva"
    pins = json.loads((gsva / "P087-STUDY.json").read_text(encoding="utf-8"))["archives"]
    names = ("GSE47189-GPL6947_series_matrix.txt.gz", "GPL6947.annot.gz", "author-code.zip")
    paths = [args.sources / name for name in names]
    for path in paths:
        if digest(path) != pins["official_source_sha256"][path.name]:
            raise ValueError(f"Restore the pinned P087 input {path.name}")
    member = "src/Additional_Analysis/MDM_ActivationConditions_Analysis.R"
    with zipfile.ZipFile(paths[-1]) as z:
        code_sha = hashlib.sha256(z.read(member)).hexdigest()
        if code_sha != pins["source_member_sha256"][member]:
            raise ValueError("Unexpected P087 analysis source")
    args.out.mkdir(parents=True)
    synthetic = compare(args.java, args.jar, args.rscript, args.out / "synthetic")
    prep = args.prepared
    if prep is None:
        prep = args.out / "prepared"
        prep.mkdir()
        subprocess.run([args.rscript, "--vanilla", here / "prepare.R", *paths[:2], prep], check=True)
    expr = prep / "expression.tsv.gz"
    ref = table(prep / "reference.tsv", "gene")
    study = dict(conditions=67, genes=len(ref), reference_sha256=digest(prep / "reference.tsv"),
                 author_script_sha256=code_sha, targets={})
    for marker in ("OLR1", "GPNMB"):
        dest = args.out / marker
        subprocess.run([args.java, "-jar", args.jar, "r-stats", "cor", "--input", expr,
                        "--x", marker, "--screen-id", "sample_id", "--method", "pearson",
                        "--out", dest], check=True)
        observed = table(dest / "correlations.tsv", "group")
        if list(observed) != list(ref):
            raise ValueError(f"{marker} gene order differs")
        errors = []
        for gene, row in observed.items():
            if (row["n"], row["omitted"], row["inference"]) != ("67", "0", "PEARSON_T"):
                raise ValueError(f"Unexpected observations for {marker}/{gene}")
            r = float(ref[gene][marker])
            error = abs(float(row["estimate"]) - r)
            if not error <= 2e-12:
                raise ValueError(f"{marker}/{gene} discrepancy {error}")
            errors.append(error)
        study["targets"][marker] = dict(coefficients=len(errors), max_absolute_error=max(errors),
                                      self_correlation=float(observed[marker]["estimate"]))
    counts = {}
    for case, expected in (("missing", 3), ("partial", 2)):
        source, dest = args.out / (case + ".tsv"), args.out / case
        if expected == 2:
            source.write_text("id\tx\ty\na\t1\t3\na\t2\t2\na\t3\t1\nb\t4\t1\n", encoding="utf-8")
        result = subprocess.run([args.java, "-jar", args.jar, "r-stats", "cor", "--input", source,
                                 "--x", "x", "--y", "y", "--group", "id", "--method", "pearson",
                                 "--out", dest], capture_output=True)
        label = "SKIP3" if expected == 3 else "FAIL2"
        if (result.returncode != expected or (dest / "correlations.tsv").exists()
                or label.encode() not in result.stderr or label not in (dest / "WARNINGS.md").read_text()):
            raise ValueError(f"Check {case} prerequisite handling")
        counts[case] = result.returncode
    report = dict(synthetic=synthetic, public_expression=study, exit_codes=counts)
    (args.out / "checks.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
