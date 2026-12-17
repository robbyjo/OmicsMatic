"""Check numerical PCA and projection with pinned package examples and the installed R implementations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def sources():
    # The three sources identify the algorithm revisions reviewed. R executes installed packages.
    return {
        "bigutilsr-R_pca-project.R": [
            "https://raw.githubusercontent.com/cran/bigutilsr/1174e2e7615caf1e2c3da52f453d525f949bb3cc/R/pca-project.R",
            "6c5651d4185a919e4c437a5143d58597b3d2ba65d5b6867e99a410786ebb776a"
        ],
        "bigsnpr-R_bed-projectPCA.R": [
            "https://raw.githubusercontent.com/cran/bigsnpr/43e37921c0de4855567dc2bfd0dfd9ac271746fd/R/bed-projectPCA.R",
            "a9ed5b5ee8a34588dcbc88bb8fc51dea7643d0bcaab99037e8d2542598de06f7"
        ],
        "bigstatsr-R_SVD.R": [
            "https://raw.githubusercontent.com/cran/bigstatsr/15f61b9e6a47cd2edd927b58c35a0c7a66075566/R/SVD.R",
            "ffd924fde0a3b52ac64b6aa60649bf2b7fa65c64ffa9d4da1cb35358866e340b"
        ],
        "three-pops.rds": [
            "https://raw.githubusercontent.com/cran/bigutilsr/1174e2e7615caf1e2c3da52f453d525f949bb3cc/inst/testdata/three-pops.rds",
            "a39efc58d5d24004f37a119b199ba55e1abfd89e799f2bc8b7fe263228961eec"
        ]
    }


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        header, *rows = csv.reader(f, delimiter="\t")
    require(len(set(header)) == len(header), path)
    require(all(len(row) == len(header) for row in rows), path)
    return header, rows


def compare(args, d, source, jar):
    def run(label, mode, data, *flags):
        target = d/label
        cmd = [args.java, "-jar", jar, "pca-project", mode, "--input", data, *flags,
               "--out", target, "--no-config", "--no-log"]
        subprocess.run(cmd, check=True, cwd=d, timeout=480)
        return target

    fit = run("fitted", "fit", d/"training.tsv", "--components", "7", "--scaling", "binomial")
    product = run("weighted", "product", d/"target.tsv", "--loadings", d/"weights.tsv")
    axes = ["PC"+str(i) for i in range(1, 8)]
    ref_header, ref = table(d/"loadings.tsv")
    fit_header, actual = table(fit/"loadings.tsv")
    require(fit_header == ref_header == ["feature","center","scale",*axes], "Axis mismatch")
    require(len(ref) == len(actual) == 4542, "Feature count")
    signs = {}
    for j, name in enumerate(axes, 3):
        dot = math.fsum(float(x[j])*float(y[j]) for x, y in zip(ref, actual))
        require(abs(abs(dot)-1) < 1e-8, "Check rotation for "+name)
        signs[name] = 1 if dot > 0 else -1

    checks = {}

    def check(label, output, reference, rows, align=False, tolerance=1e-7):
        header, values = table(output)
        expected, controls = table(d/(reference+".tsv"))
        require(expected == header and len(values) == len(controls) == rows, label)
        errors = []
        for got, want in zip(values, controls):
            require(got[0] == want[0], "Row key mismatch for "+label)
            for j, name in enumerate(header[1:], 1):
                sign = signs.get(name, 1) if align else 1
                error = abs(sign*float(got[j])-float(want[j]))
                require(math.isfinite(error) and error <= tolerance, (label, got[0], name, error))
                errors.append(error)
        checks[label] = dict(values=len(errors), max_abs_error=max(errors), tolerance=tolerance)

    check("reference", fit/"reference.tsv", "reference", 400, True)
    check("loadings", fit/"loadings.tsv", "loadings", 4542, True)
    check("spectrum", fit/"spectrum.tsv", "spectrum", 7)
    check("product", product/"scores.tsv", "product", 117)
    for tag, model in [("fixed", d), ("refit", fit)]:
        result = run(tag, "project", d/"target.tsv", "--loadings", model/"loadings.tsv",
                     "--spectrum", model/"spectrum.tsv")
        check(tag+"_scores", result/"scores.tsv", "scores", 117, model == fit)
        check(tag+"_oadp", result/"oadp.tsv", "oadp", 117, model == fit)
        replay = run(tag+"_replay", "adjust", result/"scores.tsv", "--spectrum", model/"spectrum.tsv")
        for name in ("oadp.tsv", "diagnostics.tsv"):
            require(digest(replay/name) == digest(result/name), tag+" replay mismatch for "+name)
        names, diagnostics = table(result/"diagnostics.tsv")
        require(names == ["id","rho","gap","condition_ratio"] and len(diagnostics) == 117, tag)
        for row in diagnostics:
            require(all(0 < float(v) < math.inf for v in row[1:]), "Unstable "+tag)
    return dict(checks=checks, training=400, targets=117, features=4542, components=7,
                exact_replays=2, numeric_values=sum(c["values"] for c in checks.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source","jar","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    source, jar = args.source.resolve(), args.jar.resolve()
    files = {}
    for name, (url, sha) in sources().items():
        path = source/name
        require(digest(path) == sha, f"Restore original {name} from {url}")
        files[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    results = dict(jar_sha256=digest(jar), inputs=files)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", source], check=True, cwd=d, timeout=240)
        results["reference_runtime"] = (d/"runtime.txt").read_text().splitlines()
        results.update(compare(args, d, source, jar))
    for name, record in files.items():
        require(digest(source/name) == record["sha256"], "Input changed during test")
    require(digest(jar) == results["jar_sha256"], "JAR changed")
    report = json.dumps(results, allow_nan=False, ensure_ascii=False, indent=2)
    with args.out.open("x", encoding="utf8") as f:
        f.write(report+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            sys.exit(3)
        print("FAIL2. Check reference or Java command output.", exc, file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print("FAIL2. Check inputs, runtime and output path.", exc, file=sys.stderr)
        sys.exit(2)
