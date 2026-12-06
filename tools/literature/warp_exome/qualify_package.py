"""Check the assembled CLI, exit codes, original source closure and native scientific outputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir()
    jar = args.jar.resolve()
    gradle = jar.parent.parent
    resources = "org/jlinalg/omics/warp-exome/"
    source = Path(__file__).resolve().parents[3]
    checked_resources = {}
    classes = {}
    with ZipFile(jar) as z:
        for name in z.namelist():
            if name.startswith(resources) and not name.endswith("/"):
                data = z.read(name)
                assert data == (source / "src/main/resources" / name).read_bytes(), name
                checked_resources[name[len(resources):]] = hashlib.sha256(data).hexdigest()
            if name.startswith("org/jlinalg/cli/WarpExome") and name.endswith(".class"):
                data = z.read(name)
                assert data == (gradle / "classes/java/main" / name).read_bytes(), name
                classes[name] = hashlib.sha256(data).hexdigest()
    assert len(checked_resources) == 14 and classes
    cases = {}
    def run(name, code, *flags):
        dest = root / name
        result = subprocess.run([args.java, "-jar", str(jar), "warp-exome", *map(str, flags),
                                 "--out", str(dest)], capture_output=True, text=True, timeout=45)
        assert result.returncode == code, (name, result.stdout, result.stderr)
        status = json.loads((dest / "analysis-status.json").read_bytes())
        assert status["exit_code"] == code and (dest / "manifest.yaml").is_file()
        if code:
            assert f"{'SKIP' if code == 3 else 'FAIL'}{code}" in result.stderr
            assert (dest / "WARNINGS.md").read_text(encoding="utf-8").strip() in result.stderr
            assert not (dest / "outputs.json").exists() and not (dest / "out").exists()
        assert not (dest / "products").exists() and not (dest / "work").exists()
        cases[name] = status
        return dest

    help_text = subprocess.check_output([args.java, "-jar", str(jar), "warp-exome", "--help"], text=True)
    assert "validate-original" in help_text and "contamination-resources" in help_text
    def write(name, text):
        path = root / name
        path.write_bytes(text.encode())
        return path

    for op, opt in [("validate-original", "--womtool-jar"), ("run-original", "--cromwell-jar")]:
        run("missing-engine-" + op, 3, op, "--release", "3.0.4", opt, root / "absent.jar")
    run("unknown-release", 2, "validate-original", "--release", "3.1.0")
    run("missing-intervals", 3, "scatter", "--intervals", root / "absent.interval_list",
        "--scatter-count", "3", "--break-bands", "10")
    selfsm = write("sample.selfSM", "FREELK0\tFREELK1\tFREEMIX\n0\t-150\t0.03\n")
    adjusted = run("adjusted-contamination", 0, "contamination", "--self-sm", selfsm)
    assert float((adjusted / "contamination.txt").read_text()) == 0.04
    broken = write("invalid.selfSM", "FREELK0\tFREELK1\tFREEMIX\n0\t0\t0.03\n")
    failed = run("invalid-likelihood", 2, "contamination", "--self-sm", broken)
    assert not (failed / "contamination.txt").exists()
    interval = write("capture.interval_list", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n"
                     "chr1\t8\t18\t+\tfirst\nchr1\t25\t33\t-\tsecond\n")
    scatter = run("target-scatter", 0, "scatter", "--intervals", interval,
                  "--scatter-count", "2", "--break-bands", "0")
    rows = (scatter / "scatter.tsv").read_text().splitlines()
    assert [r.split("\t")[-1] for r in rows[1:]] == ["11", "9"]
    for row in rows[1:]:
        assert (scatter / row.split("\t")[1]).is_file()
    run("single-shard-wdl-output", 2, "scatter", "--intervals", interval,
        "--scatter-count", "1", "--break-bands", "0")
    bed = write("panel.bed", "chr1\t7\t8\tA\tC\nchr1\t18\t19\tC\tG\nchr1\t32\t33\tG\tT\n")
    ud = write("panel.UD", "11\n22\n33\n")
    mu = write("panel.mu", "0.1\n0.2\n0.3\n")
    panel = run("synchronized-site-subset", 0, "contamination-resources", "--targets", interval,
                "--sites-bed", bed, "--sites-ud", ud, "--sites-mu", mu, "--bait-set", "design")
    assert (panel / "target_overlap_counts.txt").read_text().splitlines() == ["1","0","1"]
    assert (panel / "design.panel.UD").read_text().splitlines() == ["11","33"]
    assert (panel / "design.panel.mu").read_text().splitlines() == ["0.1","0.3"]
    suites = {}
    for file in (gradle / "test-results/test").glob("TEST-org.jlinalg.cli.WarpExome*Test.xml"):
        suite = ElementTree.parse(file).getroot()
        assert all(int(suite.get(k)) == 0 for k in ("skipped", "failures", "errors"))
        suites[suite.get("name")] = int(suite.get("tests"))
    assert len(suites) == 2 and sum(suites.values()) >= 10
    record = dict(status="PASS", jar_sha256=digest(jar), jar_bytes=jar.stat().st_size,
                  local_tests=suites, packaged_cases=cases, packaged_resource_sha256=checked_resources,
                  tested_jar_class_sha256=classes)
    (root / "build.json").write_bytes((json.dumps(record,indent=2)+"\n").encode())
    print(record["jar_sha256"], len(cases), "packaged cases;", sum(suites.values()), "JUnit tests")


if __name__ == "__main__":
    main()
