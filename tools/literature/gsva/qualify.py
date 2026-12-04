"""Qualify the shipped gsva-score command against direct calls to the selected Bioconductor packages."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
import random
import shutil
import subprocess
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def design(root):
    rng = random.Random(14012615)
    data = [[f"Sample-{j:02d}"] + [rng.randrange(21) for _ in range(18)] + [0] for j in range(14)]
    sets = [["zeta", "d", "G2", "G4", "G1", "G7", "G8", "absent"],
            ["alpha", "d", "G13", "G8", "G10"], ["constant", "d", "stable"], ["one", "d", "G12"]]
    cases = []
    for edition, types in (("1.40.1", [("Poisson", "summarized-experiment", "double"), ("Gaussian", "matrix", "double"),
                                       ("none", "matrix", "double"), ("Poisson", "matrix", "integer")]),
                           ("2.6.15", [("auto", "matrix", "double"), ("auto", "matrix", "integer"),
                                       ("Gaussian", "summarized-experiment", "double"), ("none", "matrix", "double"),
                                       ("Poisson", "matrix", "integer")])):
        for index, (kernel, typ, storage) in enumerate(types + [("Gaussian", "matrix", "double")]):
            name = f"{edition}-{index}-{kernel}-{storage}"
            minimum = 99 if index == len(types) else 1 if index == 0 else 2
            maximum = 100 if minimum == 99 else 4 if index == 1 else 200
            case = (name, edition, kernel, typ, storage, minimum, maximum)
            cases.append(case)
            path = root / name
            path.mkdir()
            expression = [list(row) for row in data]
            if storage == "double":
                for row in expression:
                    for k in range(1, len(row) - 1):
                        row[k] += (k % 4) * 0.125
            table(path / "expression.tsv", [["sample_id", *[f"G{i}" for i in range(18)], "stable"], *expression])
            with (path / "expression.tsv").open("rb") as src, gzip.GzipFile(str(path / "expression.tsv.gz"), "wb", mtime=0) as dst:
                shutil.copyfileobj(src, dst)
            members = [list(g) for g in sets]
            if index == 2:
                members[1].append("G13")
            table(path / "sets.gmt", members)
    table(root / "cases.tsv", [["id", "edition", "kernel", "type", "storage", "min", "max"], *cases])
    return cases


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "legacy", "modern", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir()
    editions = {"1.40.1": a.legacy.resolve(), "2.6.15": a.modern.resolve()}
    cases = design(a.out)
    ref = Path(__file__).with_name("reference.R").resolve()

    def references(item):
        ver, runtime = item
        with (a.out / (ver + "-reference.log")).open("w") as log:
            subprocess.run([runtime, "--vanilla", ref, a.out.resolve(), ver], stdout=log, stderr=subprocess.STDOUT, check=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(references, editions.items()))
    records = []

    def compare(case):
        name, version, kernel, typ, storage, mini, maxi = case
        path = a.out / name
        cmd = ["java", "-Xmx512m", "-jar", a.jar, "gsva-score", "--matrix", path / "expression.tsv.gz",
               "--gene-sets", path / "sets.gmt", "--edition", version, "--kernel", kernel, "--input-class", typ,
               "--storage", storage, "--min-size", str(mini), "--max-size", str(maxi), "--rscript", editions[version],
               "--out", path / "java"]
        with (path / "packaged.log").open("w") as log:
            run = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        direct = path / "original.tsv"
        result = path / "java/results"
        assert run.returncode == (0 if direct.exists() else 2), (name, run.returncode)
        row = {"case": name, "kernel": kernel, "class": typ, "storage": storage,
               "size_bounds": [mini, maxi], "exit": run.returncode}
        warnings = path / "java/WARNINGS.md"
        if direct.is_file():
            assert (result / "scores.tsv").read_bytes() == direct.read_bytes(), name
            with direct.open() as f:
                scored = list(csv.reader(f, delimiter="\t"))
            info = json.loads((result / "runtime.json").read_bytes())
            assert info["edition"] == version and info["storage_mode"] == storage and info["kernel"] == kernel
            assert info["features"] == 19 and info["samples"] == 14
            assert (result / "coverage.tsv").is_file() and "absent" in (result / "unmatched.tsv").read_text()
            assert warnings.is_file()
            if version == "2.6.15":
                assert "Rows with constant values are discarded" in warnings.read_text(), name
                expectation = {"auto": "Poisson" if storage == "integer" else "Gaussian",
                               "Poisson": "Poisson", "Gaussian": "Gaussian", "none": "none"}[kernel]
                ecdf = ("Direct row-wise ECDFs estimation" if expectation == "none" else
                        "Row-wise ECDF estimation with " + expectation + " kernels")
                assert ecdf in (path / "java/manifest.yaml").read_text(), (name, ecdf)
                row["upstream_ecdf_message_verified"] = ecdf
                row["upstream_constant_filter_warning_promoted"] = True
            row.update(scores=14 * (len(scored[0]) - 1), surviving_sets=scored[0][1:],
                       scores_original_and_packaged_sha256=digest(direct))
        else:
            assert (path / "original-error.txt").is_file() and not result.exists() and warnings.is_file()
            row["original_error"] = (path / "original-error.txt").read_text().strip()
        return row

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        records = list(pool.map(compare, cases))
    first = a.out / cases[0][0]
    base = ["java", "-Xmx512m", "-jar", a.jar, "gsva-score", "--matrix", first / "expression.tsv",
            "--gene-sets", first / "sets.gmt"]
    negative = {}
    for label, extra, expected in [
        ("missing_runtime", ["--rscript", a.out / "unavailable"], 3),
        ("wrong_runtime_edition", ["--rscript", a.legacy, "--edition", "2.6.15"], 3),
        ("legacy_auto", ["--kernel", "auto"], 2)
    ]:
        target = a.out / label
        run = subprocess.run(base + extra + ["--out", target], text=True, capture_output=True)
        assert run.returncode == expected and not (target / "results").exists()
        negative[label] = {"exit": expected, "diagnostic": (target / "WARNINGS.md").read_text().strip()}
    result = {"jar_sha256": digest(a.jar), "direct_reference_sha256": digest(ref),
              "verifier_sha256": digest(Path(__file__)), "case_count": len(records),
              "identical_numeric_scores_and_ordered_identifiers": sum(r.get("scores", 0) for r in records),
              "controls": records, "diagnostic_controls": negative}
    (a.out / "PACKAGE-CONTROLS.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result["case_count"], result["identical_numeric_scores_and_ordered_identifiers"], flush=True)


if __name__ == "__main__":
    main()
