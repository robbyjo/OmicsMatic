"""Exercise the packaged public CLI and record the source and local JUnit qualification."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
PREFIX = "src/main/java/org/jlinalg/cli/"
TESTS = "src/test/java/org/jlinalg/cli/"


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def qualify(base, java, revision):
    project = base / "project-build"
    jar, = (project / "cli").glob("*.jar")
    scratch = base / ("package-controls-" + revision[:12])
    scratch.mkdir()
    cases = {}

    def write(name, content):
        file = scratch / name
        file.write_text(content, encoding="utf8")
        return file

    def invoke(name, expected, *args, directory=True):
        out = scratch / name
        cmd = [java, "-jar", str(jar), "gistic", *map(str, args)]
        if directory:
            cmd += ["--out", str(out)]
        env = {k: v for k, v in os.environ.items() if k != "GISTIC_EXECUTABLE"}
        p = subprocess.run(cmd, capture_output=True, text=True, errors="replace", env=env, timeout=120)
        assert p.returncode == expected, (name, p.returncode, p.stderr)
        cases[name] = {"exit": p.returncode}
        if directory:
            status = json.loads((out / "analysis-status.json").read_text())
            assert status["exit_code"] == expected and (out / "manifest.yaml").is_file()
            if expected:
                assert ("SKIP3" if expected == 3 else "FAIL2") in (out / "WARNINGS.md").read_text()
        return out

    invoke("root-help", 0, "--help", directory=False)
    seg = write("input.seg", "sample1\t1\t1\t5\t2\t0.5\nsample2\t1\t1\t3\t1\t-0.25\n")
    mk = write("markers.tsv", "m1\t1\t3\nm2\t1\t4\nm3\t3\t1\n")
    result = invoke("native-markers", 0, "marker-profile", "--segments", seg, "--markers", mk, "--unit", "copy-change")
    rows = list(csv.DictReader((result / "marker-profile.tsv").read_text().splitlines(), delimiter="\t"))
    assert [r["n_covered"] for r in rows] == ["2", "1", "0"] and rows[0]["del_mean"] == "0.25"
    broad = write("broad.txt", "Arm\t# Genes\tAmp frequency\tAmp z-score\tAmp q-value\tDel frequency\tDel z-score\tDel q-value\n1p\t4\t0.5\t1\t0.05\t0.25\t1\t0.25\n")
    genes = write("amp.txt", "cytoband\t1p36\nq value\t0.0001\nresidual q value\t0.001\nwide peak boundaries\tchr1:10-20\ngenes in wide peak\tA\n")
    one = invoke("native-report", 0, "report", "--broad", broad, "--amp-genes", genes, "--genome-build", "hg19")
    result = invoke("native-compare", 0, "compare", "--reference", one, "--observed", one)
    rows = list(csv.DictReader((result / "overlaps.tsv").read_text().splitlines(), delimiter="\t"))
    assert len(rows) == 1 and float(rows[0]["jaccard"]) == 1 and int(rows[0]["intersection_bp"]) == 11
    score = write("scores.gistic", "Type\tChromosome\tStart\tEnd\t-log10(q-value)\tG-score\taverage amplitude\tfrequency\nAmp\t1\t10\t21\t2\t0.125\t0.5\t0.25\nDel\t1\t5\t25\t3\t0.2\t0.8\t0.25\n")
    plot = invoke("native-plot", 0, "plot", "--scores", score)
    tree = ET.parse(plot / "scores.svg")
    assert len([p for p in tree.iter() if p.get("data-field")]) == 4
    invoke("missing-registered-engine", 3, "run", "--segments", seg, "--refgene", mk, "--executable", scratch / "unavailable-gistic")
    invoke("missing-input", 3, "plot", "--scores", scratch / "absent")
    bad = write("overlap.seg", "A\t1\t1\t2\t1\t0\nA\t1\t2\t3\t1\t1\n")
    invoke("overlapping-segment", 2, "marker-profile", "--segments", bad, "--markers", mk, "--unit", "log2")
    incomplete = write("bad.gistic", "invalid\ntable\n")
    invoke("invalid-scores", 2, "plot", "--scores", incomplete)
    junit = {}
    for file in sorted((project / "test-results/test").glob("TEST-*Gistic*Test.xml")):
        suite = ET.parse(file).getroot()
        assert all(int(suite.get(k, "0")) == 0 for k in ("failures", "errors", "skipped"))
        junit[suite.get("name")] = [test.get("name") for test in suite.findall("testcase")]
    assert len(junit) >= 4 and sum(map(len, junit.values())) >= 14
    src = [*ROOT.glob(PREFIX + "Gistic*.java"), ROOT / (PREFIX + "JLinAlgCli.java"), *ROOT.glob(TESTS + "Gistic*Test.java")]
    sources = {}
    for file in sorted(src):
        name = file.relative_to(ROOT).as_posix()
        content = git("cat-file", "blob", revision + ":" + name)
        assert content.replace(b"\r\n", b"\n") == file.read_bytes().replace(b"\r\n", b"\n"), name
        sources[name] = hashlib.sha256(content).hexdigest()
    return dict(status="PASS", build="Java 21 and Gradle 9.7.1, offline test --tests org.jlinalg.cli.Gistic*Test executableJar",
                source_commit=revision, jar_sha256=digest(jar), jar_bytes=jar.stat().st_size, sources=sources,
                focused_junit=junit, windows_packaged_cases=cases, upstream_runtime="SKIP3. Registered GISTIC executable unavailable. Supply a registered local installation and matching MATLAB runtime.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--java", required=True)
    p.add_argument("--revision", required=True)
    p.add_argument("--receipt", type=Path, required=True)
    args = p.parse_args()
    result = qualify(args.base.resolve(), args.java, args.revision)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(result["jar_sha256"], result["jar_bytes"], len(result["windows_packaged_cases"]))
