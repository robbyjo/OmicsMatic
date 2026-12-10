"""Verify the LTPI executable and local JUnit results against committed sources."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("build", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--source", required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    jar, = (args.build / "cli").glob("*.jar")
    cli = Path("src/main/java/org/jlinalg/cli")
    resources = Path("src/main/resources")
    files = [cli / "JLinAlgCli.java", cli / "SpageRandomState.java", *cli.glob("Ltpi*.java"),
             *Path("src/test/java/org/jlinalg/cli").glob("Ltpi*Test.java"),
             *(resources / "org/jlinalg/cli/ltpi").glob("*")]
    hashes = {}
    for path in sorted(files):
        committed = subprocess.check_output(["git", "show", args.source + ":" + path.as_posix()])
        actual = path.read_bytes()
        if path.suffix == ".java":
            actual = actual.replace(b"\r\n", b"\n")
        assert sha(committed) == sha(actual), path
        hashes[path.as_posix()] = sha(committed)
    checked = {}
    with zipfile.ZipFile(jar) as z:
        base = args.build / "classes/java/main"
        directory = base / "org/jlinalg/cli"
        for cls in [directory / "JLinAlgCli.class", directory / "SpageRandomState.class", *directory.glob("Ltpi*.class")]:
            name = cls.relative_to(base).as_posix()
            checked[name] = sha(z.read(name))
            assert checked[name] == sha(cls.read_bytes())
        assert all("org/jlinalg/cli/" + p.stem + ".class" in checked for p in cli.glob("Ltpi*.java"))
        for file in (p for p in files if "resources" in p.parts):
            assert sha(z.read(file.relative_to(resources).as_posix())) == hashes[file.as_posix()]
    groups = {}
    for path in (args.build / "test-results/test").glob("TEST-*.xml"):
        suite = ET.parse(path).getroot()
        assert all(suite.get(key) == "0" for key in ("failures", "errors", "skipped"))
        groups[suite.get("name")] = int(suite.get("tests"))
    assert groups == {"org.jlinalg.cli.LtpiOriginalCliTest": 3, "org.jlinalg.cli.LtpiRankCliTest": 3,
                      "org.jlinalg.cli.LtpiNativeCliTest": 6}
    def run(*parts):
        return subprocess.run([args.java, "-jar", str(jar), *parts], capture_output=True, text=True,
                              encoding="utf-8", errors="replace")
    helps = [["--help"], ["ltpi", "--help"], *[["ltpi", op, "--help"] for op in ("binary-original", "quantitative", "quantitative-original", "select", "select-original", "rank-int")]]
    for parts in helps:
        result = run(*parts)
        assert result.returncode == 0 and ("ltpi" if len(parts) < 3 else parts[1]) in result.stdout.lower(), parts
    bad = run("ltpi", "unknown-operation")
    assert bad.returncode == 2 and "FAIL2" in bad.stderr
    output = dict(status="PASS", source_commit=args.source, jar_sha256=sha(jar.read_bytes()), jar_bytes=jar.stat().st_size,
                  source_blob_sha256=hashes, packaged_class_sha256=checked, test_groups=groups,
                  total_tests=sum(groups.values()), help_commands=helps, unknown_operation_exit=bad.returncode)
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(output, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
