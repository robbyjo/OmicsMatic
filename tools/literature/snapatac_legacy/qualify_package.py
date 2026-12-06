"""Run packaged Windows controls and record the JAR, compiled source and regression suites."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]


def hash_file(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(base, java, revision):
    project = base / "project-build"
    jar, = (project / "cli").glob("*.jar")
    scratch = base / ("package-controls-" + revision[:12])
    scratch.mkdir()
    cases = {}

    def write(name, content):
        file = scratch / name
        file.write_text(content, encoding="utf-8")
        return file

    def invoke(name, expected, *args, output=True):
        dest = scratch / name
        cmd = [java, "-jar", str(jar), "snapatac", *map(str, args)]
        if output:
            cmd += ["--out", str(dest)]
        result = subprocess.run(cmd, capture_output=True, text=True, errors="replace", timeout=180)
        assert result.returncode == expected, (name, result.returncode, result.stderr)
        cases[name] = {"exit": result.returncode}
        if output:
            status = json.loads((dest / "analysis-status.json").read_bytes())
            assert status["exit_code"] == expected and (dest / "manifest.yaml").is_file()
            if expected:
                assert ("SKIP3" if expected == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text()
        return dest

    def read(path):
        with path.open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    invoke("command-help", 0, "--help", output=False)
    features = write("features.tsv", "feature\tchromosome\tstart\tend\tstrand\nA\tchr1\t1\t3\t*\nB\tchr1\t8\t10\t*\nC\tchr2\t1\t4\t*\n")
    cell_ids = [f"cell{i}" for i in range(1, 13)]
    cells = write("cells.tsv", "cell\n" + "\n".join(cell_ids) + "\n")
    observed = [{1, 2, 3, 4, 6, 9}, {3, 6, 8, 10, 11, 12}, set(range(1, 13))]
    records = [f"{row} {col} 2" for row, ids in enumerate(observed, 1) for col in sorted(ids)]
    matrix = write("counts.mtx", f"%%MatrixMarket matrix coordinate integer general\n3 12 {len(records)}\n" + "\n".join(records) + "\n")
    axes = ["--features", features, "--cells", cells]
    binary = invoke("binarize-counts", 0, "binarize", "--matrix", matrix, *axes)
    cols = read(binary / "bin-coverage.tsv")
    assert [int(r["positive_cells"]) for r in cols] == [6, 6, 12]
    inputs = ["--matrix", binary / "matrix.mtx", *axes]
    names = write("ref.tsv", "cell\ncell12\ncell1\n")
    pairs = invoke("selected-jaccard", 0, "jaccard", *inputs, "--reference-cells", names)
    rows = read(pairs / "jaccard.tsv")
    assert rows[0]["cell1"] == "1.0" and abs(float(rows[0]["cell12"]) - 1/3) < 1e-15
    expr = write("expression.tsv", "cell\tgeneX\n" + "".join(f"{key}\t{i}\n" for i, key in enumerate(cell_ids)))
    windows = write("windows.tsv", "gene\tchromosome\tstart\tend\tstrand\ngeneX\tchr1\t1\t12\t*\n")
    native = invoke("original-model", 0, "links", *inputs, "--expression", expr, "--windows", windows)
    default = read(native / "links.tsv")
    assert len(default) == 2 and float(default[0]["zvalue"]) < 0 and float(default[0]["Pval"]) == 1
    eligible = write("pairs.tsv", "gene\tfeature\ngeneX\tA\ngeneX\tB\n")
    uniform = invoke("explicit-pairs-model", 0, "links-pairs", *inputs, "--expression", expr, "--pairs", eligible)
    raw = read(uniform / "links.tsv")
    assert len(raw) == 2 and 0 < float(raw[0]["Pval"]) < 1 and float(raw[0]["beta"]) == float(default[0]["beta"])
    missing = scratch / "unavailable-Rscript"
    for op, args in (("extract", ["--snap-file", matrix]), ("diffusion", inputs),
                     ("links-r", [*inputs, "--expression", expr, "--windows", windows])):
        invoke("missing-runtime-" + op, 3, op, *args, "--rscript", missing)
    invoke("missing-matrix", 3, "jaccard", "--matrix", scratch / "absent", *axes)
    invoke("nonbinary-jaccard", 2, "jaccard", "--matrix", matrix, *axes)
    invoke("single-original-candidate", 2, "links", *inputs, "--expression", expr, "--windows",
           write("singleton.tsv", "gene\tchromosome\tstart\tend\tstrand\ngeneX\tchr1\t1\t3\t*\n"))

    suites = {}
    for file in sorted((project / "test-results/test").glob("TEST-*.xml")):
        suite = ET.parse(file).getroot()
        assert all(int(suite.get(k, "0")) == 0 for k in ("failures", "errors", "skipped"))
        suites[suite.get("name")] = [test.get("name") for test in suite.findall("testcase")]
    assert {"SnapAtacBinsTest", "SnapAtacLinksTest", "TwoSampleMrStatisticsTest"} == {k.split(".")[-1] for k in suites}
    main = Path("src/main/java/org/jlinalg")
    tests = Path("src/test/java/org/jlinalg")
    files = [main / "cli" / (name + ".java") for name in ("SnapAtacBins","SnapAtacMatrix","SnapAtacBinomial","SnapAtacCli","SnapAtacLinks","JLinAlgCli")]
    files += [main / "mr/TwoSampleMrSmallQr.java", main / "regression/RSmallWeightedQr.java",
              tests / "mr/TwoSampleMrStatisticsTest.java",tests / "cli/SnapAtacLinksTest.java",tests / "cli/SnapAtacBinsTest.java",
              Path("src/main/resources/org/jlinalg/omics/snapatac/legacy.R")]
    sources = {}
    for file in files:
        path = file.as_posix()
        content = subprocess.check_output(["git","cat-file","blob",revision + ":" + path], cwd=ROOT)
        assert content.replace(b"\r\n",b"\n") == (ROOT / file).read_bytes().replace(b"\r\n",b"\n"), path
        sources[path] = hashlib.sha256(content).hexdigest()
    return dict(status="PASS", build="Java 21; Gradle 9.7.1 offline focused test and executableJar",
                source_commit=revision, jar_sha256=hash_file(jar), jar_bytes=jar.stat().st_size,
                sources=sources, focused_junit=suites, windows_packaged_cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--java", required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    receipt = run(args.base.resolve(), args.java, args.revision)
    args.receipt.write_bytes((json.dumps(receipt, indent=2) + "\n").encode())
    print(receipt["jar_sha256"], receipt["jar_bytes"], len(receipt["windows_packaged_cases"]))
