"""Bind the packaged fineSTRUCTURE command to its source and run Windows entry-point checks."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo","build","java","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--implementation",required=True)
    args = parser.parse_args()
    repo, build = args.repo.resolve(), args.build.resolve()
    jar, = (build/"gradle-output/cli").glob("omicsmatic-*.jar")
    git = ["git","-C",str(repo)]
    commit = subprocess.check_output([*git,"rev-parse",args.implementation+"^{commit}"],text=True).strip()
    with jar.open("rb") as stream:
        digest = hashlib.file_digest(stream,"sha256").hexdigest()
    with ZipFile(jar) as pkg:
        compiled = {p:sha(pkg.read(p)) for p in pkg.namelist()
                    if p.endswith(".class") and (p.startswith(("org/jlinalg/cli/FineStructure","org/jlinalg/genetics/FineStructure"))
                       or p == "org/jlinalg/cli/JLinAlgCli.class")}
    source = {}
    tracked = [*sorted(repo.glob("src/main/java/org/jlinalg/*/FineStructure*.java")),
               *sorted(repo.glob("src/test/java/org/jlinalg/cli/FineStructure*.java")),
               repo/"src/main/java/org/jlinalg/cli/JLinAlgCli.java"]
    for path in tracked:
        rel = path.relative_to(repo).as_posix()
        blob = subprocess.check_output([*git,"show",f"{commit}:{rel}"])
        assert blob.replace(b"\r\n",b"\n") == path.read_bytes().replace(b"\r\n",b"\n"), rel
        source[rel] = sha(blob)
    suites = {}
    for xml in sorted((build/"gradle-output/test-results/test").glob("TEST-*FineStructure*.xml")):
        suite = ET.parse(xml).getroot()
        assert all(int(suite.get(key,"0")) == 0 for key in ("failures","errors","skipped"))
        suites[suite.get("name")] = [item.get("name") for item in suite.findall("testcase")]
    assert len(suites) >= 3 and len(suites["org.jlinalg.cli.FineStructureCliTest"]) == 11
    checks = []
    run = [str(args.java),"-jar",str(jar),"finestructure"]
    help_text = subprocess.check_output([*run,"--help"],text=True)
    with TemporaryDirectory(dir=build,prefix="adapter-verification-") as tmp:
        work = Path(tmp)
        example = build/"empirical"
        count = example/"EastAsiaSimple.EMlinked.chunkcounts.out"
        mcmc = example/"EastAsiaSimple.EMlinked.mcmc.xml"
        tree = example/"EastAsiaSimple.EMlinked.tree.xml"
        panel = repo/"docs/literature/finestructure/paper-topologies"
        prefixes = work/"prefixes.txt"
        prefixes.write_text("missing-test\n",encoding="utf-8")
        cases = {
            "coincidence":["--counts",count,"--mcmc",mcmc],
            "copying-matrix":["--counts",count,"--state",tree],
            "calibration-factor":["--paintings",prefixes],
            "clade-counts":["--tree",panel/"P180-S10.nwk","--counts",panel/"P180-S10-counts.tsv"],
            "mcmc-original":["--release","4.1.1","--counts",count],
            "tree-original":["--release","4.0.1","--counts",count,"--mcmc",mcmc],
            "extract-original":["--release","0.0.2","--counts",count,"--state",mcmc,"--extract","coincidence"],
            "paint-original":["--release","4.1.1","--phase",work/"missing-phase","--ids",work/"missing-ids","--unlinked","true"],
            "combine-original":["--release","4.1.1","--paintings",prefixes]}
        for op, opts in cases.items():
            assert op in help_text
            out = work/op
            executable = op.endswith("-original")
            if executable:
                opts.extend(["--runtime-dir",work/"intentionally-absent"])
            proc = subprocess.run([str(v) for v in [*run,op,*opts,"--out",out]],text=True,capture_output=True)
            status = json.loads((out/"analysis-status.json").read_text())
            assert proc.returncode == status["exit_code"] == (3 if executable or op == "calibration-factor" else 0), (op,proc.stderr)
            if executable or op == "calibration-factor":
                assert "SKIP3" in (out/"WARNINGS.md").read_text() and not (out/"results.tsv").exists()
                meaning = "Missing source files" if op in ("combine-original","paint-original","calibration-factor") else "Missing local original installation"
            else:
                assert (out/"results.tsv").stat().st_size > 0
                meaning = json.loads((out/"summary.json").read_text())
            checks.append({"operation":op,"exit":proc.returncode,"status":status["status"],"case":meaning})
    diagnostics = json.loads((repo/"docs/literature/finestructure/ADAPTER-DIAGNOSTICS.json").read_text())
    assert diagnostics["status"] == "PASS" and diagnostics["producer_sha256"] == digest
    report = {"status":"PASS","tested_implementation_commit":commit,"jar_sha256":digest,"jar_bytes":jar.stat().st_size,
              "implementation_files":source,"packaged_entry_sha256":compiled,"packaged_commands":list(cases),
              "targeted_tests":suites,"total_tests":sum(map(len,suites.values())),
              "unit_and_regression_test_counts":{k:len(v) for k,v in suites.items()},"windows_checks":checks,
              "linux_adapter_diagnostics":len(diagnostics["cases"]),"hosted_actions_used":False,
              "upstream_releases":{"chromopainterv2":"Unmodified author C source 8431f656c9074459a6c5c51939b3b269887ace69, CC BY-NC-ND 4.0.",
                                   "chromocombine-0.0.4":"Unmodified standalone release, CC BY-NC-ND 3.0.",
                                   "0.0.2":"Separately compiled standalone original, CC BY-NC-ND 3.0. See ORIGINAL.md for genuine Linux inference and extraction.",
                                   "4.0.1,4.1.1":"Separate original releases distributed by Bristol. Noncommercial conditions and indemnities apply. The build and diagnostic controls exercise recovery for these versions."},
              "rebuild":"gradlew test --tests org.jlinalg.cli.FineStructureCliTest --tests org.jlinalg.cli.FineStructureCladesTest --tests org.jlinalg.cli.FineStructurePosteriorTest executableJar --offline",
              "java":subprocess.run([str(args.java),"-version"],capture_output=True,text=True).stderr.splitlines()}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
