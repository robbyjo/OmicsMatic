"""Bind a tested package to source and exercise its seven normal entry points on Windows."""
import argparse
import hashlib
import json
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("build", "output", "java", "work", "repo"):
        ap.add_argument("--"+name, type=Path, required=True)
    ap.add_argument("--implementation", required=True)
    args = ap.parse_args()
    out = args.work.resolve()
    out.mkdir(parents=True,exist_ok=False)
    jar, = (args.build/"gradle-output/cli").glob("omicsmatic-*.jar")
    run = [str(args.java),"-jar",str(jar.resolve()),"admixtools2"]
    file = out/"graph.tsv"
    file.write_text("from\tto\nR\tA\nR\tB\nA\tX\nB\tX\nX\tP\nA\tQ\nB\tS\n")
    lists = out/"names.txt"
    lists.write_text("P\nQ\n")
    for ext in ["geno","snp","ind"]:
        (out/("check."+ext)).write_text("placeholder for missing-runtime check\n")
    blocks = out/"blocked.rds"
    blocks.write_bytes(b"placeholder for missing-runtime check")
    specs = {
        "f2-original":["--geno-prefix",out/"check"],"qpadm-original":["--f2-rds",blocks,"--left",lists,"--right",lists,"--target","P"],
        "qpwave-original":["--f2-rds",blocks,"--left",lists,"--right",lists],"qpgraph-original":["--f2-rds",blocks,"--graph",file],
        "find-graphs-original":["--f2-rds",blocks],"compare-graphs-original":["--f2-rds",blocks,"--graph",file,"--graph2",file,"--nboot","4"],
        "graph-constraints":["--graph",file]}
    checks = []
    text = subprocess.check_output(run+["--help"],text=True)
    for name, flags in specs.items():
        assert name in text
        dest = out/name
        cmd = [*run,name,*flags,"--out",dest]
        native = name == "graph-constraints"
        if not native:
            cmd.extend(["--rscript",out/"absent-Rscript.exe"])
        result = subprocess.run(list(map(str,cmd)),capture_output=True,text=True)
        status = json.loads((dest/"analysis-status.json").read_text())
        assert result.returncode == (0 if native else 3) and status["exit_code"] == result.returncode, (name,result.stderr)
        if native:
            assert sorted((dest/"results.tsv").read_text().splitlines()[1:]) == ["P\t1","Q\t0","S\t0"]
        else:
            assert "SKIP3" in result.stderr and "ADAPTER.md" in result.stderr and not list(dest.glob("*.rds")) and not list(dest.glob("*.tsv"))
        checks.append({"operation":name,"exit":result.returncode,"status":status["status"],"case":"three leaves including one admixed lineage" if native else "explicitly missing Rscript; no scientific outputs"})
    git = ["git","-C",str(args.repo)]
    commit = subprocess.check_output([*git,"rev-parse",args.implementation+"^{commit}"],text=True).strip()
    base = "src/main/java/org/jlinalg/"
    names = [base+"cli/"+n+".java" for n in ["JLinAlgCli","AdmixTools2Cli","AdmixTools2Inputs","AdmixTools2Original","AdmixTools2GraphCheck"]]
    names += [base+"genetics/AdmixtureGraphDepth.java"]
    names += ["src/test/java/org/jlinalg/cli/"+n+".java" for n in ["AdmixTools2CliTest","AdmixTools2GraphCheckTest"]]
    names += ["src/main/resources/org/jlinalg/admixtools2/"+n for n in ["release.json","models.R","original.R"]]
    bound = {}
    for name in names:
        blob = subprocess.check_output([*git,"show",f"{commit}:{name}"])
        assert blob.replace(b"\r\n",b"\n") == (args.repo/name).read_bytes().replace(b"\r\n",b"\n"),name
        bound[name] = sha(blob)
    with ZipFile(jar) as z:
        binary = {s:sha(z.read(s)) for s in z.namelist() if s.startswith(("org/jlinalg/cli/AdmixTools2","org/jlinalg/genetics/AdmixtureGraphDepth","org/jlinalg/admixtools2/")) and not s.endswith("/") or s=="org/jlinalg/cli/JLinAlgCli.class"}
        for name in names[-3:]:
            rel = name.removeprefix("src/main/resources/")
            assert z.read(rel).replace(b"\r\n",b"\n") == (args.repo/name).read_bytes().replace(b"\r\n",b"\n")
    suites = {}
    for xml in sorted((args.build/"gradle-output/test-results/test").glob("TEST-*AdmixTools2*.xml")):
        suite = ET.parse(xml).getroot()
        assert int(suite.get("tests")) and all(int(suite.get(k,0))==0 for k in ["failures","errors","skipped"])
        suites[suite.get("name")] = [t.get("name") for t in suite.findall("testcase")]
    assert len(suites)==2
    with jar.open("rb") as handle: h = hashlib.file_digest(handle,"sha256").hexdigest()
    args.output.write_text(json.dumps({"status":"PASS","tested_implementation_commit":commit,"jar_sha256":h,"jar_bytes":jar.stat().st_size,
        "implementation_files":bound,"packaged_entry_sha256":binary,"packaged_commands":list(specs),"targeted_tests":suites,
        "total_tests":sum(map(len,suites.values())),"unit_and_regression_test_counts":{n:len(v) for n,v in suites.items()},
        "windows_checks":checks,"upstream_license":"GPL-3","upstream_tag":"v2.0.1","upstream_package_version":"2.0.0",
        "upstream_source":"b9be65b5e62144c94467ac7868b754a6a00b0e68","hosted_actions_used":False,
        "rebuild":"gradlew test --tests org.jlinalg.cli.AdmixTools2CliTest --tests org.jlinalg.cli.AdmixTools2GraphCheckTest executableJar --offline",
        "java":subprocess.run([str(args.java),"-version"],capture_output=True,text=True).stderr.splitlines()},indent=2)+"\n")


if __name__ == "__main__":
    main()
