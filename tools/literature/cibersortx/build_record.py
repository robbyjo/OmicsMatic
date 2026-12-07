#!/usr/bin/env python3
"""Bind an OmicsMatic executable JAR to CIBERSORTx source, compiled classes, dependencies and actual tests."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile

def sha(data):
    return hashlib.sha256(data).hexdigest()

def normalized(data):
    return data.replace(b"\r\n",b"\n")

def git(repo,*args):
    return subprocess.check_output(["git","-C",str(repo),*args])

def require(condition,diagnostic):
    if not condition:
        raise ValueError(diagnostic)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,default=Path("."))
    p.add_argument("--commit",required=True)
    p.add_argument("--build",type=Path,required=True,help="Gradle project build directory containing classes, cli and test-results")
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--dependency",type=Path,required=True,help="Resolved Maven libsvm-3.35.jar")
    p.add_argument("--windows-checks",type=Path,required=True)
    p.add_argument("--jdk",required=True,help="JDK distribution and observed version from this build")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    repo=a.repo.resolve()
    commit=git(repo,"rev-parse",a.commit+"^{commit}").decode().strip()
    require(re.fullmatch("[0-9a-f]{40}",commit),"Invalid implementation commit")
    source_paths={"build.gradle","gradle/wrapper/gradle-wrapper.properties","src/main/resources/META-INF/LICENSE-libsvm.txt",
                  "src/main/java/org/jlinalg/singlecell/RelativeFractionSvr.java"}
    cli="src/main/java/org/jlinalg/cli/"
    for name in ["JLinAlgCli","FollowupSupport","OwnedProcesses","OmniPathTable","DelimitedData"]:
        source_paths.add(cli+name+".java")
    for d in ["src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli","src/test/java/org/jlinalg/singlecell"]:
        source_paths.update(x.relative_to(repo).as_posix() for glob in ("Cibersortx*.java","RelativeFractionSvr*Test.java") for x in (repo/d).glob(glob))
    sources={}
    for path in sorted(source_paths):
        committed=git(repo,"show",commit+":"+path)
        require(normalized((repo/path).read_bytes())==normalized(committed),"Working source differs from selected commit: "+path)
        sources[path]=sha(committed)
    gradle_file=(repo/"build.gradle").read_text()
    require("tw.edu.ntu.csie:libsvm:3.35" in gradle_file,"Gradle dependency coordinate changed")
    dep_classes={}
    jar_classes={}
    with zipfile.ZipFile(a.dependency) as dep, zipfile.ZipFile(a.jar) as jar:
        for entry in dep.namelist():
            if entry.startswith("libsvm/") and entry.endswith(".class"):
                data=dep.read(entry)
                require(data==jar.read(entry),"Packaged solver bytecode differs: "+entry)
                dep_classes[entry]=sha(data)
        require(len(dep_classes)>10,"Missing solver implementation")
        prefixes=[x.removeprefix("src/main/java/").removesuffix(".java") for x in source_paths if x.startswith("src/main/java/")]
        for entry in jar.namelist():
            if entry.endswith(".class") and any(entry==x+".class" or entry.startswith(x+"$") for x in prefixes):
                data=jar.read(entry)
                require(data==(a.build/"classes/java/main"/entry).read_bytes(),"Packaged and tested class differ: "+entry)
                jar_classes[entry]=sha(data)
        require(all(x+".class" in jar_classes for x in prefixes),"Missing packaged implementation class")
        licence=jar.read("META-INF/LICENSE-libsvm.txt")
        require(normalized(licence)==normalized((repo/"src/main/resources/META-INF/LICENSE-libsvm.txt").read_bytes()),"Packaged LIBSVM license changed")
    tests={}
    for suite in sorted((a.build/"test-results/test").glob("TEST-*.xml")):
        xml=ET.parse(suite).getroot()
        if not re.search(r"\.(Cibersortx|RelativeFractionSvr)",xml.attrib["name"]): continue
        require(all(int(xml.attrib.get(k,0))==0 for k in ["failures","errors","skipped"]),"Incomplete targeted tests: "+xml.attrib["name"])
        names=[e.attrib["name"] for e in xml.findall("testcase")]
        require(len(names)==int(xml.attrib["tests"]),"XML case count differs")
        tests[xml.attrib["name"]]=names
    for suitename in ("CibersortxFractionsTest","CibersortxNativeTest","CibersortxOriginalTest"):
        require(any(k.endswith("."+suitename) for k in tests),"Missing tests: "+suitename)
    jar_digest=sha(a.jar.read_bytes())
    windows=json.loads(a.windows_checks.read_text())
    require(windows.get("status")=="PASS" and windows.get("jar_sha256")==jar_digest,"Windows smoke check belongs to a different build")
    require(windows.get("skipped_licensed_execution") is True and windows.get("unavailable_original_commands")==2,"Original skip coverage missing")
    wrapper=(repo/"gradle/wrapper/gradle-wrapper.properties").read_text()
    version=re.search(r"gradle-([\d.]+)-(?:bin|all)\.zip",wrapper).group(1)
    record={"status":"PASS","tested_implementation_commit":commit,"jar_sha256":jar_digest,"jar_bytes":a.jar.stat().st_size,
            "implementation_files":sources,"packaged_class_sha256":jar_classes,"packaged_resource_sha256":{"META-INF/LICENSE-libsvm.txt":sha(licence)},
            "dependency":{"coordinate":"tw.edu.ntu.csie:libsvm:3.35","license":"BSD-3-Clause","copyright":"Chih-Chung Chang and Chih-Jen Lin",
                "maven_jar_sha256":sha(a.dependency.read_bytes()),"maven_jar_bytes":a.dependency.stat().st_size,"packaged_class_sha256":dep_classes,
                "source":"https://github.com/cjlin1/libsvm/tree/v335","maven":"https://repo.maven.apache.org/maven2/tw/edu/ntu/csie/libsvm/3.35/"},
            "unit_and_regression_test_counts":{k:len(v) for k,v in tests.items()},"targeted_tests":tests,"total_tests":sum(map(len,tests.values())),
            "packaged_commands":["fractions","prepare-reference","summarize-fractions","signature-original","fractions-original"],
            "windows_checks":windows,"jdk":a.jdk,"gradle":version,"hosted_actions_used":False,
            "rebuild":"gradlew test --tests org.jlinalg.cli.Cibersortx*Test executableJar",
            "runtime_scope":"The three native commands use the JVM. Original vendor execution was skipped at the user's request. No CIBERSORTx binary or credentials are distributed."}
    a.output.write_text(json.dumps(record,indent=2)+"\n")

if __name__=="__main__":
    main()
