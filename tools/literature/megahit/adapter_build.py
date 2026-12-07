#!/usr/bin/env python3
"""Bind a MEGAHIT package to its exact source, classes, upstream notice and recorded checks."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "build", "java", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--implementation", required=True)
    args = parser.parse_args()
    repo, build = args.repo.resolve(), args.build.resolve()
    gradle = build / "gradle-output"
    jar, = (gradle / "cli").glob("omicsmatic-*.jar")
    commit = subprocess.check_output(["git", "-C", str(repo), "rev-parse",
                                      args.implementation + "^{commit}"], text=True).strip()
    family = repo / "docs/literature/megahit"
    expected = json.loads((family / "ADAPTER-DIAGNOSTICS.json").read_text())
    sha = digest(jar)
    assert expected["status"] == "PASS"
    assert expected["producer_sha256"] == sha
    assert len(expected["cases"]) == expected["count"] >= 11
    code = repo / "src/main/java/org/jlinalg/cli"
    notice = "META-INF/NOTICE-MEGAHIT.txt"
    sources = sorted(code.glob("MegaHit*.java")) + [code / "JLinAlgCli.java"]
    tests = sorted((repo / "src/test/java/org/jlinalg/cli").glob("MegaHit*Test.java"))
    resource = repo / "src/main/resources" / notice
    source_hashes = {}
    for path in sources + tests + [resource]:
        rel = path.relative_to(repo).as_posix()
        original = subprocess.check_output(["git", "-C", str(repo), "show", f"{commit}:{rel}"])
        assert original.replace(b"\r\n", b"\n") == path.read_bytes().replace(b"\r\n", b"\n"), rel
        source_hashes[rel] = hashlib.sha256(original).hexdigest()
    with ZipFile(jar) as package:
        entries = {name: hashlib.sha256(package.read(name)).hexdigest()
                   for name in sorted(package.namelist())
                   if name.endswith(".class") and (name.startswith("org/jlinalg/cli/MegaHit")
                                                   or name == "org/jlinalg/cli/JLinAlgCli.class")}
        assert package.read(notice) == resource.read_bytes()
    for name, value in entries.items():
        assert digest(gradle / "classes/java/main" / name) == value, name
    assert {p.stem for p in sources} <= {Path(n).stem for n in entries}
    suites = {}
    for xml in sorted((gradle / "test-results/test").glob("TEST-*MegaHit*Test.xml")):
        suite = ET.parse(xml).getroot()
        assert all(int(suite.get(k, "0")) == 0 for k in ("errors", "failures", "skipped"))
        suites[suite.get("name")] = [case.get("name") for case in suite.findall("testcase")]
        assert len(suites[suite.get("name")]) == int(suite.get("tests"))
    total = sum(map(len, suites.values()))
    assert len(suites) == 2 and total == 13
    commands = ["filter-contigs", "finalize", "read-stat", "assemble-original"]
    cli = [str(args.java), "-jar", str(jar), "megahit"]
    help_text = subprocess.check_output([*cli, "--help"], text=True)
    assert all(op in help_text for op in commands)
    smoke = []
    with TemporaryDirectory(dir=build, prefix="entry-check-") as temp:
        d = Path(temp)
        assembly = d / "fixed.fa"
        assembly.write_text(">fixed\nACGT\n")
        files = d / "bins.list"
        files.write_text("fixed.fa\n")
        cases = [("read-stat", ["--release", "1.2.9", "--inputs", files], 0),
                 ("assemble-original", ["--release", "1.2.9", "--single", assembly, "--runtime-dir", d / "absent"], 3),
                 ("assemble-original", ["--release", "1.1.4", "--single", assembly, "--k-list", "20"], 2)]
        for i, (op, options, exit_code) in enumerate(cases):
            out = d / f"check-{i}"
            result = subprocess.run([*cli, op, *map(str, options), "--out", str(out)],
                                    capture_output=True, text=True, timeout=60)
            state = json.loads((out / "analysis-status.json").read_text())
            assert state["exit_code"] == result.returncode == exit_code, (op, result.stderr)
            if exit_code == 0:
                assert (out / "read-stats.tsv").read_text().splitlines()[1].split("\t")[:2] == ["1", "4"]
            else:
                assert ("SKIP3" if exit_code == 3 else "FAIL2") in (out / "WARNINGS.md").read_text()
                assert not (out / "final.contigs.fa").exists()
            smoke.append({"operation": op, "exit": exit_code, "status": state["status"]})
    report = {"status": "PASS", "tested_implementation_commit": commit, "jar_sha256": sha,
              "jar_bytes": jar.stat().st_size, "implementation_files": source_hashes,
              "packaged_entry_sha256": entries, "packaged_notice": {notice: digest(resource)},
              "packaged_commands": commands, "targeted_tests": suites, "total_tests": total,
              "windows_checks": smoke, "linux_adapter_diagnostics": len(expected["cases"]),
              "original_source_commits": {"1.1.4":"b70d24b8d719af9161e5329005bc41111110dc18", "1.2.9":"d729cca1e201ca16749b67f750b0bc5465c9a990"}, "release": "MEGAHIT v1.1.4 and v1.2.9",
              "upstream_notice": "GPLv3 upstream releases. Packaged NOTICE-MEGAHIT.txt credits the authors.",
              "hosted_actions_used": False,
              "java": subprocess.run([str(args.java), "-version"], capture_output=True, text=True).stderr.splitlines(),
              "rebuild": "gradlew test --tests org.jlinalg.cli.MegaHit*Test executableJar --no-daemon --offline"}
    args.output.write_bytes((json.dumps(report, indent=2) + "\n").encode())
    print("PASS", sha, total, "tests", len(smoke), "packaged Windows checks")


if __name__ == "__main__":
    main()
