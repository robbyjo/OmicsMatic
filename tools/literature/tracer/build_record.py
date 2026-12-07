"""Bind the packaged Tracer entry point, native statistics and graphics and focused tests to a source revision."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def record(repo, work, revision, qualified):
    pkg = "src/main/java/org/jlinalg/cli/"
    source = [pkg + n + ".java" for n in ("TracerCli","TracerChain","TracerStatistics","TracerMarginal","TracerPlot","JLinAlgCli","FollowupSupport")]
    source += ["src/main/java/org/jlinalg/plot/" + n + ".java" for n in ("PlotOptions","PlotSupport","PlotTheme","Plot","XYPlotBuilder","LegendPosition")]
    source += ["src/test/java/org/jlinalg/cli/TracerCliTest.java","src/test/java/org/jlinalg/cli/TracerPlotTest.java",
               "build.gradle","gradle/wrapper/gradle-wrapper.properties"]
    hashes = {}
    for name in source:
        blob = subprocess.check_output(["git", "-C", repo, "show", revision + ":" + name])
        if (repo / name).read_bytes().replace(b"\r\n", b"\n") != blob.replace(b"\r\n", b"\n"):
            raise ValueError("Uncommitted source differs: " + name)
        hashes[name] = sha(blob)
    build = work / "gradle-output"
    jar, = (build / "cli").glob("omicsmatic-*.jar")
    windows = json.loads((work / "windows-final" / "windows.json").read_bytes())
    if windows["status"] != "PASS" or windows["original_numeric_fields_compared"] != 466 or windows["maximum_absolute_error"] != 0:
        raise ValueError("Windows full original comparison is missing")
    with jar.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if windows["jar_sha256"] != digest or qualified != digest:
        raise ValueError("Windows/Linux producer does not match the packaged JAR")
    classes = {}
    with zipfile.ZipFile(jar) as product:
        for name in source:
            if not name.startswith("src/main/java/"):
                continue
            key = name.removeprefix("src/main/java/").removesuffix(".java")
            matches = [i for i in product.namelist() if i == key + ".class" or i.startswith(key+"$") and i.endswith(".class")]
            if not matches:
                raise ValueError("Missing compiled class " + key)
            for item in matches:
                data = product.read(item)
                if data != (build / "classes/java/main" / item).read_bytes():
                    raise ValueError("Packaged class differs: " + item)
                classes[item] = sha(data)
    tests = {}
    for name in ("TracerCliTest", "TracerPlotTest"):
        suite = "org.jlinalg.cli." + name
        target = ET.parse(build / "test-results/test" / ("TEST-" + suite + ".xml")).getroot()
        if any(int(target.get(k, 0)) for k in ("skipped", "failures", "errors")):
            raise ValueError("Focused tests failed or skipped")
        methods = [t.get("name") for t in target.findall("testcase")]
        if not methods or int(target.get("tests")) != len(methods):
            raise ValueError("Incomplete focused test evidence")
        tests[suite] = methods
    return dict(status="PASS",tested_implementation_commit=revision,jar_sha256=digest,jar_bytes=jar.stat().st_size,
                implementation_files=hashes,packaged_class_sha256=classes,unit_and_regression_test_counts={k:len(v) for k,v in tests.items()},
                targeted_tests=tests,total_tests=sum(len(v) for v in tests.values()),packaged_commands=["summarize","plot"],
                windows_checks=windows,hosted_actions_used=False,jdk="Eclipse Temurin 21.0.4+7",gradle="9.7.1",
                rebuild="gradlew test --tests org.jlinalg.cli.Tracer*Test executableJar")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","work","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--commit",required=True)
    p.add_argument("--linux-sha256",required=True)
    a=p.parse_args()
    result=record(a.repo,a.work,a.commit,a.linux_sha256)
    a.out.write_bytes((json.dumps(result,indent=2)+"\n").encode())
    print(result["total_tests"],"tests;",len(result["packaged_class_sha256"]),"packaged class files")
