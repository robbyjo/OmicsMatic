"""Check the installed CLI classes, platform controls and focused tests against a Git revision."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile

CLASSES = ("HaploGrepCli","HaploGrepFiles","JLinAlgCli","FollowupSupport","OwnedProcesses")
BASE = "src/main/java/org/jlinalg/cli/"
TEST = "org.jlinalg.cli.HaploGrepCliTest"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def record(repo,work,commit,linux_sha):
    build=work/"gradle-output"
    jar,=(build/"cli").glob("omicsmatic-*.jar")
    with jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    checks=json.loads((work/"windows.json").read_bytes())
    if (checks["status"]!="PASS" or digest!=linux_sha or checks["jar_sha256"]!=digest
        or set(checks["releases"])!={"2.1.16","2.1.25","2.4.0"}
        or not all(v["direct_and_packaged_byte_identical"] and v["haplogroup"]=="H100" for v in checks["releases"].values())):
        raise ValueError("Missing original platform controls for this package")
    files=[BASE+c+".java" for c in CLASSES] + ["src/test/java/org/jlinalg/cli/HaploGrepCliTest.java",
                                                "build.gradle","gradle/wrapper/gradle-wrapper.properties"]
    sources={}
    for name in files:
        frozen=subprocess.check_output(["git","-C",repo,"show",commit+":"+name])
        if (repo/name).read_bytes().replace(b"\r\n",b"\n")!=frozen.replace(b"\r\n",b"\n"):
            raise ValueError("Current source differs from revision: "+name)
        sources[name]=sha(frozen)
    compiled={}
    with zipfile.ZipFile(jar) as package:
        names=package.namelist()
        for cls in CLASSES:
            prefix="org/jlinalg/cli/"+cls
            primary=prefix+".class"
            if names.count(primary)!=1:raise ValueError("Missing or duplicated "+primary)
            for name in names:
                if name!=primary and not (name.startswith(prefix+"$") and name.endswith(".class")):continue
                data=package.read(name)
                if data!=(build/"classes/java/main"/name).read_bytes():raise ValueError("Packaged class differs: "+name)
                compiled[name]=sha(data)
    suite=ET.parse(build/"test-results/test"/("TEST-"+TEST+".xml")).getroot()
    methods=[node.get("name") for node in suite.findall("testcase")]
    if not methods or int(suite.get("tests"))!=len(methods) or any(int(suite.get(f,"0")) for f in ["failures","errors","skipped"]):
        raise ValueError("Focused test execution is incomplete")
    return dict(status="PASS",tested_implementation_commit=commit,jar_sha256=digest,jar_bytes=jar.stat().st_size,
                implementation_files=sources,packaged_class_sha256=compiled,targeted_tests={TEST:methods},
                unit_and_regression_test_counts={TEST:len(methods)},total_tests=len(methods),
                packaged_commands=["haplogrep classify-original"],windows_checks=checks,hosted_actions_used=False,
                rebuild="gradlew test --tests org.jlinalg.cli.HaploGrepCliTest executableJar")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("repo","work","out"):p.add_argument("--"+n,type=Path,required=True)
    for n in ("commit","linux-sha256"):p.add_argument("--"+n,required=True)
    a=p.parse_args()
    a.out.write_bytes((json.dumps(record(a.repo,a.work,a.commit,a.linux_sha256),indent=2)+"\n").encode())
