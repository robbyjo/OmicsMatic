#!/usr/bin/env python3
"""Exercise PLINK2's mean imputation, allele counts and BridgePRS profile formula."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def packed(codes):
    return bytes(sum(codes[i+j] << (2*j) for j in range(4)) for i in range(0, len(codes), 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--plink2", default="plink2")
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--result", required=True, type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    cases = {
        "mixed": (["1 a 0 100 A G", "1 b 0 110 C T", "1 c 0 121 A C"],
                  ["a A G 1.3", "b T C -0.75", "c A C 1.7"],
                  [[1 if i % 8 == 0 else 2 if i < 55 else 3 for i in range(64)],
                   [1 if i % 3 == 0 else 0 for i in range(64)], [3] * 63 + [1]]),
        "missing-founders": (["1 d 0 200 A C"], ["d A C 1"], [[1] * 56 + [0] * 8])
    }
    version = subprocess.check_output([args.plink2, "--version"], text=True).strip()
    result = {}
    for name, (bim, weights, calls) in cases.items():
        home = work / name
        home.mkdir()
        (home / "geno.bim").write_text("\n".join(bim) + "\n")
        (home / "geno.fam").write_text("".join(
            f"F p{i} " + ("0 0" if i < 56 else "p1 p2") + " 2 -9\n" for i in range(64)))
        (home / "geno.bed").write_bytes(bytes([0x6c, 0x1b, 1]) + b"".join(packed(row) for row in calls))
        (home / "model").write_text("snp effect.allele ref.allele effect\n" + "\n".join(weights) + "\n")
        with (home / "comparison.log").open("w") as log:
            subprocess.run([args.plink2, "--bfile", "geno", "--threads", "1", "--score", "model", "1", "2", "4",
                            "header-read", "cols=+nallele,+denom,+dosagesum,+scoresums", "--out", "original"],
                           cwd=home, stdout=log, stderr=log, check=True)
            subprocess.run(["java", "-jar", str(jar), "bridgeprs", "score-weights", "--weights", "model",
                            "--bfile", "geno", "--out", "native"], cwd=home, stdout=log, stderr=log, check=True)
        with (home / "original.sscore").open() as stream:
            plink = list(csv.DictReader(stream, delimiter="\t"))
        with (home / "native/scores.tsv").open() as stream:
            native = list(csv.DictReader(stream, delimiter="\t"))
        assert len(native) == len(plink) == 64
        max_errors = dict(avg=0., sum=0., profile=0.)
        nonzero = 0
        for p, n in zip(plink, native, strict=True):
            assert (n["FID"], n["IID"]) == (p["#FID"], p["IID"])
            for key in ["ALLELE_CT", "DENOM", "NAMED_ALLELE_DOSAGE_SUM"]:
                assert int(n[key]) == int(p[key])
            expected = dict(avg=float(p["effect_AVG"]), sum=float(p["effect_SUM"]),
                            profile=float(p["effect_AVG"]) * int(p["ALLELE_CT"]))
            actual = dict(avg=float(n["SCORE1_AVG"]), sum=float(n["SCORE1_SUM"]), profile=float(n["profile_score"]))
            for key in expected:
                assert math.isclose(expected[key], actual[key], abs_tol=1e-7, rel_tol=5.1e-6), (name, key, expected, actual)
                max_errors[key] = max(abs(actual[key] - expected[key]), max_errors[key])
            nonzero += int(abs(actual["sum"] - actual["profile"]) > 1e-10)
        assert nonzero > 0
        result[name] = dict(people=64, founders=56, variants=len(calls),
                            rows_where_profile_differs_from_sum=nonzero, max_printed_absolute_difference=max_errors)
    with jar.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    args.result.write_text(json.dumps(dict(plink=version, jar_sha256=sha, cases=result), indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
