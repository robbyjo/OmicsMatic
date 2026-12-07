"""Verify the Windows package, original-engine availability diagnostics, and source-bound build evidence."""
import argparse
import hashlib
import json
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    args = argparse.ArgumentParser(description=__doc__)
    for name in ("build", "output", "java", "work", "repo"):
        args.add_argument("--" + name, type=Path, required=True)
    args.add_argument("--implementation", required=True)
    a = args.parse_args()
    a.work.mkdir(parents=True, exist_ok=False)
    jar, = (a.build / "gradle-output/cli").glob("omicsmatic-*.jar")
    jar = jar.resolve()
    with jar.open("rb") as f:
        artifact_sha = hashlib.file_digest(f, "sha256").hexdigest()
    programs = ("qpdstat", "qp3pop", "qpadm", "qpwave", "qpgraph")
    java = [str(a.java), "-jar", str(jar), "admixtools"]
    help_text = subprocess.check_output([*java, "--help"], text=True)
    checks = []
    missing = a.work.resolve() / "absent-upstream-runtime"
    for method in programs:
        command = method + "-original"
        assert command in help_text
        out = a.work.resolve() / method
        p = subprocess.run([*java, command, "--runtime-dir", str(missing), "--release", "7.0.1",
                            "--out", str(out)], capture_output=True, text=True)
        status = json.loads((out / "analysis-status.json").read_text())
        assert p.returncode == 3 and status == {"status": "skipped", "exit_code": 3}
        assert "SKIP3" in p.stderr and "ADAPTER.md" in p.stderr
        assert not (out / "results.tsv").exists() and not (out / "report.txt").exists()
        checks.append({"operation": command, "missing_original_runtime_exit": p.returncode,
                       "status": status["status"], "help_lists_operation": True,
                       "actionable_warning": True, "scientific_products": 0})
    git = ["git", "-C", str(a.repo)]
    prefix = "src/main/java/org/jlinalg/cli/"
    files = [prefix + s + ".java" for s in ("AdmixToolsCli", "AdmixToolsMethod", "AdmixToolsReport", "AdmixToolsSnpAudit", "JLinAlgCli")]
    files.append("src/test/java/org/jlinalg/cli/AdmixToolsCliTest.java")
    bound = {}
    commit = subprocess.check_output([*git, "rev-parse", a.implementation + "^{commit}"], text=True).strip()
    for name in files:
        blob = subprocess.check_output([*git, "show", f"{commit}:{name}"])
        assert blob.replace(b"\r\n", b"\n") == (a.repo / name).read_bytes().replace(b"\r\n", b"\n"), name
        bound[name] = digest(blob)
    with ZipFile(jar) as z:
        classes = {s: digest(z.read(s)) for s in z.namelist()
                   if s.startswith("org/jlinalg/cli/AdmixTools") and s.endswith(".class") or s == "org/jlinalg/cli/JLinAlgCli.class"}
    assert len(classes) >= 4
    xml, = (a.build / "gradle-output/test-results/test").glob("TEST-*AdmixToolsCliTest.xml")
    suite = ET.parse(xml).getroot()
    assert int(suite.get("tests")) > 0 and all(int(suite.get(k, 0)) == 0 for k in ("failures", "errors", "skipped"))
    tests = [t.get("name") for t in suite.findall("testcase")]
    a.output.write_text(json.dumps({"status": "PASS", "tested_implementation_commit": commit, "jar_sha256": artifact_sha,
        "jar_bytes": jar.stat().st_size, "implementation_files": bound, "packaged_class_sha256": classes,
        "targeted_tests": tests, "total_tests": len(tests), "unit_and_regression_test_counts": {suite.get("name"): len(tests)},
        "packaged_commands": [m + "-original" for m in programs], "windows_checks": checks,
        "original_runtime": "Five external C executables per source release, qualified separately on Linux.",
        "java": subprocess.run([str(a.java), "-version"], capture_output=True, text=True).stderr.splitlines(),
        "hosted_actions_used": False, "rebuild": "gradlew test --tests org.jlinalg.cli.AdmixToolsCliTest executableJar --offline"},
        indent=2) + "\n")


if __name__ == "__main__":
    main()
