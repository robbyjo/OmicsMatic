"""Verify compiled classes, the original R resource and the normal packaged Ballgown CLI."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile


def verify(build, jar, java, commit):
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
    tests = {}
    for report in (build / "test-results/test").glob("TEST-*Ballgown*.xml"):
        suite = ElementTree.parse(report).getroot()
        if any(int(suite.get(key)) for key in ("errors", "skipped", "failures")):
            raise ValueError("Incomplete or failing suite: " + str(report))
        tests[suite.get("name")] = int(suite.get("tests"))
    for group in ("BallgownNativeCliTest", "BallgownOriginalCliTest"):
        if tests.get("org.jlinalg.cli." + group, 0) < 5:
            raise ValueError("Incomplete test group: " + group)
    bridge = "org/jlinalg/cli/ballgown/original.R"
    with ZipFile(jar) as zipped:
        resource = zipped.read(bridge)
        if resource != (root / "src/main/resources" / bridge).read_bytes():
            raise ValueError("Executable R bridge differs from source")
        classes = build / "classes/java/main"
        compiled = list(classes.rglob("*.class"))
        if not compiled:
            raise ValueError("No compiled project classes")
        for cls in compiled:
            if cls.read_bytes() != zipped.read(cls.relative_to(classes).as_posix()):
                raise ValueError("Packaged class differs: " + str(cls))
    commands = [(["--help"], "ballgown --help"), (["ballgown", "--help"], "stattest-original"),
                (["ballgown", "expression", "--help"], "--samples"),
                (["ballgown", "expression-original", "--help"], "expression-original"),
                (["ballgown", "stattest-original", "--help"], "--min-transcript-fpkm-variance")]
    for args, token in commands:
        result = subprocess.run([java, "-jar", jar, *args], capture_output=True, text=True, errors="replace")
        if result.returncode or token not in result.stdout:
            raise ValueError("Packaged help failed: " + " ".join(args))
    failure = subprocess.run([java, "-jar", jar, "ballgown", "unknown-operation"], capture_output=True, text=True)
    if failure.returncode != 2 or "ballgown --help" not in failure.stderr or "FAIL2" not in failure.stderr:
        raise ValueError("Invalid operation lacks actionable guidance")
    sources = [root / "src/main/java/org/jlinalg/cli/JLinAlgCli.java", root / "src/main/resources" / bridge]
    for folder in ("src/main/java/org/jlinalg/cli", "src/test/java/org/jlinalg/cli"):
        sources.extend(sorted((root / folder).glob("Ballgown*.java")))
    hashes = {}
    for source in sources:
        name = source.relative_to(root).as_posix()
        blob = subprocess.check_output(["git", "show", commit + ":" + name], cwd=root)
        if blob.replace(b"\r\n", b"\n") != source.read_bytes().replace(b"\r\n", b"\n"):
            raise ValueError("Checked-out source differs from commit: " + name)
        hashes[name] = hashlib.sha256(blob).hexdigest()
    with jar.open("rb") as f:
        jar_hash = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(status="PASS", source_commit=commit, source_blob_sha256=hashes, jar_sha256=jar_hash,
                jar_bytes=jar.stat().st_size, compiled_classes_verified=len(compiled),
                r_bridge_sha256=hashlib.sha256(resource).hexdigest(), test_groups=tests, total_tests=sum(tests.values()),
                help_commands=[args for args, _ in commands], unknown_operation_exit=failure.returncode, hosted_actions_used=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("build", "jar", "out"):
        p.add_argument("--" + arg, type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--commit", required=True)
    args = p.parse_args()
    result = verify(args.build, args.jar, args.java, args.commit)
    with args.out.open("x") as dest:
        dest.write(json.dumps(result, indent=2) + "\n")
