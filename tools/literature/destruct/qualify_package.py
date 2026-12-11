"""Check the public CLI, failure paths and Gradle test reports for the packaged DeStruct commands."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def qualify(java, jar, reports, stage):
    stage.mkdir()
    commands = ("call", "review", "region-summary")
    prefix = [str(java), "-jar", str(jar.resolve()), "destruct"]
    def run(*arguments):
        return subprocess.run([*prefix, *arguments, "--no-config", "--no-log"], capture_output=True, text=True)
    help_hashes = {}
    for operation in commands:
        r = run(operation, "--help")
        assert r.returncode == 0 and "destruct " + operation in r.stdout
        help_hashes[operation] = hashlib.sha256(r.stdout.encode()).hexdigest()
    bam = stage/"aligned.bam"
    bam.write_bytes(b"runtime lookup probe")
    sheet = stage/"libraries.tsv"
    sheet.write_text("library\tbam\ntumour\taligned.bam\n", encoding="utf8")
    config = stage/"caller-config.py"
    config.write_text("chromosomes=['20']\n", encoding="utf8")
    args = ("call", "--samples", str(sheet.resolve()), "--reference", str(stage.resolve()),
            "--executable", str((stage/"missing-destruct").resolve()), "--caller-config", str(config.resolve()))
    cases = {}
    for name, code in (("missing_runtime", 3), ("duplicate_input", 2)):
        if name == "duplicate_input":
            with sheet.open("a", encoding="utf8") as fp:
                fp.write("normal\taligned.bam\n")
        out = stage/name
        r = run(*args, "--out", str(out.resolve()))
        assert r.returncode == code, r.stderr
        warning = (out/"WARNINGS.md").read_text(encoding="utf8")
        status = json.loads((out/"analysis-status.json").read_bytes())
        assert ("SKIP3" if code == 3 else "FAIL2") in warning
        assert not any((out/f).exists() for f in ("breakpoints.tsv", "libraries.tsv", "reads.tsv"))
        cases[name] = dict(exit_code=code, status=status, warning_sha256=checksum(out/"WARNINGS.md"))
    tests = {}
    for class_name in ("DestructReviewTest", "DestructWorkflowTest"):
        name = "org.jlinalg.cli."+class_name
        xml = ET.parse(reports/("TEST-"+name+".xml")).getroot()
        counts = {k:int(xml.attrib[k]) for k in ("tests","skipped","failures","errors")}
        assert counts["tests"]>0 and not any(counts[k] for k in ("skipped","failures","errors"))
        tests[name] = counts
    return dict(status="PASS", jar_sha256=checksum(jar), help=help_hashes, tests=tests, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for flag in ("jar", "reports", "stage"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(qualify(args.java, args.jar, args.reports, args.stage), indent=2))
