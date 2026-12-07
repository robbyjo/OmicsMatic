#!/usr/bin/env python3
"""Verify compiled dRep entries, immutable sources, actual Gradle test records and packaged CLI behavior."""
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


def run():
    args = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","build","java","output"):
        args.add_argument("--" + name, type=Path, required=True)
    args.add_argument("--implementation", required=True)
    args = args.parse_args()
    repo, build = args.repo.resolve(), args.build.resolve()
    gradle = build / "gradle-output"
    jar, = (gradle / "cli").glob("omicsmatic-*.jar")
    jar_hash = digest(jar)
    git = ["git","-C",str(repo)]
    commit = subprocess.check_output([*git,"rev-parse",args.implementation+"^{commit}"],text=True).strip()
    tracked = sorted((repo / "src/main/java/org/jlinalg/cli").glob("Drep*.java"))
    tracked += sorted((repo / "src/test/java/org/jlinalg/cli").glob("Drep*Test.java"))
    tracked += [repo / "src/main/java/org/jlinalg/cli/JLinAlgCli.java"]
    source = {}
    for path in tracked:
        rel = path.relative_to(repo).as_posix()
        blob = subprocess.check_output([*git,"show",f"{commit}:{rel}"])
        assert blob.replace(b"\r\n",b"\n") == path.read_bytes().replace(b"\r\n",b"\n"), rel
        source[rel] = hashlib.sha256(blob).hexdigest()
    with ZipFile(jar) as pkg:
        entries = {n:hashlib.sha256(pkg.read(n)).hexdigest() for n in sorted(pkg.namelist())
                   if n.endswith(".class") and (n.startswith("org/jlinalg/cli/Drep") or n=="org/jlinalg/cli/JLinAlgCli.class")}
    for name, sha in entries.items():
        assert digest(gradle / "classes/java/main" / name) == sha, name
    assert {p.stem for p in tracked if "src/main/java" in p.as_posix()} <= {Path(k).stem for k in entries}
    suites = {}
    for xml in sorted((gradle / "test-results/test").glob("TEST-*Drep*Test.xml")):
        suite = ET.parse(xml).getroot()
        assert all(int(suite.get(k,"0")) == 0 for k in ("errors","failures","skipped"))
        suites[suite.get("name")] = [t.get("name") for t in suite.findall("testcase")]
        assert len(suites[suite.get("name")]) == int(suite.get("tests"))
    assert len(suites) == 2 and sum(map(len,suites.values())) == 12
    cli = [str(args.java),"-jar",str(jar),"drep"]
    commands = ["genome-info","filter","primary-clusters","secondary-clusters","choose","compare-original","dereplicate-original"]
    help_text = subprocess.check_output([*cli,"--help"],text=True)
    assert all(op in help_text for op in commands)
    evidence = []
    with TemporaryDirectory(dir=build, prefix="entry-check-") as temp:
        d = Path(temp)
        (d/"sample.fna").write_text(">environmental-control\nACGTACGT\n")
        files = d / "assemblies.list"
        files.write_text(str(d / "sample.fna") + "\n")
        cases = [
            ("genome-info",0,["--genomes",str(files)],"genomeInformation.csv"),
            ("compare-original",3,["--genomes",str(files),"--runtime-dir",str(d / "absent")],None),
            ("dereplicate-original",2,["--genomes",str(files),"--ignore-genome-quality","true","--completeness","75"],None)]
        for op,code,opts,product in cases:
            target = d / op
            proc = subprocess.run([*cli,op,*opts,"--out",str(target)],capture_output=True,text=True,timeout=60)
            status = json.loads((target/"analysis-status.json").read_text())
            assert status["exit_code"] == proc.returncode == code, (op, proc.stderr)
            if product:
                assert (target/product).stat().st_size > 0
            else:
                assert ("SKIP3" if code == 3 else "FAIL2") in (target/"WARNINGS.md").read_text()
                assert not (target/"data_tables").exists() and not (target/"dereplicated_genomes").exists()
            evidence.append({"operation":op,"exit":code,"status":status["status"],"checked_product":product})
    directory = repo / "docs/literature/drep"
    diag = json.loads((directory/"ADAPTER-DIAGNOSTICS.json").read_text())
    assert diag["status"] == "PASS" and diag["producer_sha256"] == jar_hash
    windows = json.loads((build/"windows-linkage.json").read_text())
    assert windows["status"] == "PASS" and windows["jar_sha256"] == jar_hash
    report = {"status":"PASS","tested_implementation_commit":commit,"jar_sha256":jar_hash,"jar_bytes":jar.stat().st_size,
              "implementation_files":source,"packaged_entry_sha256":entries,"packaged_commands":commands,"targeted_tests":suites,
              "total_tests":sum(map(len,suites.values())),"unit_and_regression_test_counts":{k:len(v) for k,v in suites.items()},
              "windows_checks":evidence,"windows_linkage_cases":len(windows["cases"]),"linux_adapter_diagnostics":len(diag["cases"]),
              "input_genomes_sha256":diag["input_genomes_sha256"],"release":"dRep 2.6.2","release_license":"MIT",
              "source_sdist_sha256":diag["source_sdist_sha256"],"hosted_actions_used":False,
              "validation_platforms":"Native Windows JAR and authorized Linux original runtime. Original Linux replay and exact ANI method comparisons are recorded separately.",
              "java":subprocess.run([str(args.java),"-version"],capture_output=True,text=True).stderr.splitlines(),
              "rebuild":"gradlew test --tests org.jlinalg.cli.Drep*Test executableJar --offline"}
    args.output.write_bytes((json.dumps(report,indent=2)+"\n").encode())
    print("PASS",jar_hash,report["total_tests"],"tests",len(evidence),"Windows CLI checks")


if __name__ == "__main__":
    run()
