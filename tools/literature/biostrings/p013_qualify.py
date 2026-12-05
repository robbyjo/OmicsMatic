"""Check each packaged matrix against the exact original R result, including its dimension labels."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def run(args):
    jar = args.jar.resolve(strict=True)
    if sha(jar) != args.jar_sha256:
        raise ValueError("JAR SHA-256 differs")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    direct = output / "direct"
    original = str(Path(__file__).with_name("p013_original.R"))
    inputs = str(args.originals.resolve(strict=True))
    subprocess.run([args.rscript, "--vanilla", original, inputs, str(direct), "2.80.0"], check=True)
    cases = {}
    paper = {}
    command = ["java", "-jar", str(jar), "biostrings", "reverse-complement-pwm"]
    for input_tsv in sorted(direct.glob("*.input.tsv")):
        name = input_tsv.name.split(".", 1)[0]
        source = input_tsv
        if name == "hnf4alpha_pwm":
            source = output / (input_tsv.name + ".gz")
            source.write_bytes(gzip.compress(input_tsv.read_bytes(), mtime=0))
        actual = output / (name + ".tsv")
        subprocess.run(command + ["--matrix", str(source), "--out", str(actual)], check=True)
        expected = (direct / (name + ".direct.tsv")).read_bytes()
        if actual.read_bytes() != expected:
            raise ValueError(name + " differs from the original matrix or dimension labels")
        rows = expected.decode("utf-8").splitlines()
        group = paper if name.startswith("paper_") else cases
        group[name] = {"rows": len(rows)-1, "columns": len(rows[0].split("\t"))-1,
                       "ordered_values_and_labels_byte_exact": True}
    if len(cases) != 10 or len(paper) != 14:
        raise ValueError("Expected ten controls and all fourteen distinct paper matrices")
    result = {"operation": "Biostrings::reverseComplement(matrix)", "jar_sha256": args.jar_sha256,
              "reference_runtime": (direct / "runtime.txt").read_text().splitlines(),
              "cases": cases, "ordered_numeric_cells": sum(r["rows"]*r["columns"] for r in cases.values()),
              "paper_matrices": paper, "paper_matrix_count": len(paper),
              "paper_ordered_numeric_cells": sum(r["rows"]*r["columns"] for r in paper.values()),
              "exact_duplicate_matrices_in_second_repository": 14,
              "article_software_version_reported": None, "article_R_version": "3.6",
              "study_scope": "Original R matrix transformation on all 14 distinct P013 deposited frequency matrices. The authors explicitly name three matrices in their example R scripts. Downstream nucleosome scans and figure reproduction are outside this comparison."}
    if args.alternate_rscript:
        alternate = output / "direct-2.60.2"
        subprocess.run([args.alternate_rscript, "--vanilla", original, inputs, str(alternate), "2.60.2"], check=True)
        verified = []
        for name in [*cases, *paper]:
            for suffix in (".input.tsv", ".direct.tsv"):
                if (alternate / (name + suffix)).read_bytes() != (direct / (name + suffix)).read_bytes():
                    raise ValueError("Release-specific mismatch for " + name + suffix)
            verified.append(name)
        result["secondary_original"] = {
            "runtime": (alternate / "runtime.txt").read_text().splitlines(),
            "matrices_with_identical_input_and_output": len(verified),
            "paper_matrices_checked": len(paper),
            "software_control_matrices_checked": len(cases),
        }
    with (output / "P013-COMPARISON.json").open("x") as dst:
        json.dump(result, dst, indent=2)
        dst.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--originals", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--alternate-rscript", help="also compare identical inputs and all original results with Biostrings 2.60.2")
    run(p.parse_args())
